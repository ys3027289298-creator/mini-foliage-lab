/* season: grass colour through the year as two processes plus a two-type mix.
 *
 * Colour is not interpolated between two endpoint colours. Each grass type
 * carries two independent processes with different time constants:
 *   - hue migration, green towards yellow (chlorophyll loss)
 *   - saturation decay                   (dead litter accumulation)
 * Each runs inside its own window, so at a given date a type's colour is the
 * pair (hue, saturation) produced by the two processes, combined afterwards.
 * The processes are out of phase: the hue turns while saturation is still
 * high, and that is what puts a reddish stage into the middle of the
 * transition. Green-up in spring runs the same two processes backwards.
 *
 * Real grass is not one type. Early-spring grass greens up and goes over
 * early; late-autumn grass does the reverse. Their mix ratio varies through
 * the year via each type's presence window, so the field's transition is the
 * weighted sum of two differently-shaped curves, in two stages.
 *
 * That ratio is stored per patch. One stored ratio would force the whole
 * field onto the same curve and lose the visible patchiness mid-transition.
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* sunlit anchors in the dead state: yellow dominates without chlorophyll,
   and the tan litter leaves a residual saturation above zero */
#define H_DEAD 50.0f
#define S_DEAD 0.08f
#define L_SUN  0.55f   /* HSL lightness used to turn (hue, sat) into RGB */

typedef struct {
    float hue_green;     /* deg, fully green */
    float hue_yellow;    /* deg, fully gone over */
    float sat_green;     /* fully green */
    float green_start;   /* day green-up opens */
    float green_end;     /* day green-up closes */
    float hue_start;     /* day the autumn hue process opens */
    float hue_end;       /* day it closes */
    float sat_start;     /* day autumn saturation process opens */
    float sat_end;       /* day it closes */
    float tau_hue;       /* hue process time constant, days */
    float tau_sat;       /* saturation process time constant, days */
    float hue_overshoot; /* deg the hue dips below its route (red stage) */
    float win_mid;       /* centre of this type's annual presence */
    float win_half;      /* half-width of that presence */
} TypeParams;

/* early type: greens up early, goes over early */
static const TypeParams EARLY = {
    .hue_green = 92.0f, .hue_yellow = H_DEAD,
    .sat_green = 0.55f,
    .green_start = 30.0f, .green_end = 105.0f,
    .hue_start = 205.0f, .hue_end = 262.0f,
    .sat_start = 225.0f, .sat_end = 302.0f,
    .tau_hue = 40.0f, .tau_sat = 85.0f,
    .hue_overshoot = 34.0f,
    .win_mid = 170.0f, .win_half = 72.0f,
};

/* late type: greens up late, goes over late */
static const TypeParams LATE = {
    .hue_green = 100.0f, .hue_yellow = H_DEAD,
    .sat_green = 0.58f,
    .green_start = 70.0f, .green_end = 150.0f,
    .hue_start = 243.0f, .hue_end = 330.0f,
    .sat_start = 268.0f, .sat_end = 350.0f,
    .tau_hue = 55.0f, .tau_sat = 76.0f,
    .hue_overshoot = 42.0f,
    .win_mid = 272.0f, .win_half = 65.0f,
};

typedef struct { float hue; float sat; } Color;
typedef struct { unsigned w, h; float* weights; } WeightMap;

/* --- dates ------------------------------------------------------------ */

static int is_leap(int y) {
    return (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
}

static int days_in_year(int y) { return is_leap(y) ? 366 : 365; }

/* day of year, 1 Jan = 1; -1 for an impossible date */
static int day_of_year(int year, int month, int day) {
    static const int mdays[12] = { 31,28,31,30,31,30,31,31,30,31,30,31 };
    if (month < 1 || month > 12) return -1;
    int dim = mdays[month - 1];
    if (month == 2 && is_leap(year)) dim = 29;
    if (day < 1 || day > dim) return -1;
    int doy = day;
    for (int m = 1; m < month; m++) {
        doy += mdays[m - 1];
        if (m == 2 && is_leap(year)) doy += 1;
    }
    return doy;
}

/* --- rate from temperature and daylight -------------------------------- */

/* Warmth and long days shorten both processes: the constants are in days at
   12 C and 12 h daylight and scale down from there. */
static float rate_from_weather(float temp_c, float daylight_h) {
    float r = 1.0f + (temp_c - 12.0f) * 0.04f + (daylight_h - 12.0f) * 0.08f;
    if (r < 0.25f) r = 0.25f;
    if (r > 4.0f) r = 4.0f;
    return r;
}

/* Fraction of a process window elapsed. Not straight-line: it rises
   exponentially with the time constant, so a short constant front-loads the
   change and a long one trails it. p is linear progress 0..1; w_over_tau is
   window length over the time constant. */
static float progress(float p, float w_over_tau) {
    if (p <= 0.0f) return 0.0f;
    if (p >= 1.0f) return 1.0f;
    if (w_over_tau <= 1e-6f) return p;
    return (1.0f - expf(-p * w_over_tau)) / (1.0f - expf(-w_over_tau));
}

/* skewed weight peaking past the middle of the hue process: the dip belongs
   to the late part of the turn, not to either end of it */
static float red_weight(float u) {
    if (u <= 0.0f || u >= 1.0f) return 0.0f;
    const float a = 1.5f, b = 1.2f;
    const float m = a / (a + b);
    const float den = powf(m, a) * powf(1.0f - m, b);
    return powf(u, a) * powf(1.0f - u, b) / den;
}

/* --- one type ---------------------------------------------------------- */

/* The type's colour on a day: hue and saturation each driven by their own
   process, then combined. A straight interpolation would keep the two at the
   same phase and produce the dirty intermediate green. */
static int type_color_split(const TypeParams* tp, int doy, float temp_c,
                            float daylight_h, Color* out) {
    float rate = rate_from_weather(temp_c, daylight_h);
    float tau_h = tp->tau_hue / rate;
    float tau_s = tp->tau_sat / rate;
    float wh, ws;

    if ((float)doy < tp->hue_start) {
        /* green-up: dormant tan back to green, same two clocks */
        float span = tp->green_end - tp->green_start;
        wh = progress(((float)doy - tp->green_start) / span, span / tau_h);
        ws = progress(((float)doy - tp->green_start) / span, span / tau_s);
        out->hue = H_DEAD + (tp->hue_green - H_DEAD) * wh;
        out->sat = S_DEAD + (tp->sat_green - S_DEAD) * ws;
        return 0;
    }

    wh = progress(((float)doy - tp->hue_start) / (tp->hue_end - tp->hue_start),
                  (tp->hue_end - tp->hue_start) / tau_h);
    ws = progress(((float)doy - tp->sat_start) / (tp->sat_end - tp->sat_start),
                  (tp->sat_end - tp->sat_start) / tau_s);
    /* hue: green -> yellow, dipping below the direct route late in the turn;
       yellow that is still saturated reads as that reddish stage */
    out->hue = tp->hue_green + (tp->hue_yellow - tp->hue_green) * wh
             - tp->hue_overshoot * red_weight(wh);
    /* saturation: falls to the dead-litter floor on its own slower clock,
       so it is still high while the hue is already turning */
    out->sat = tp->sat_green + (S_DEAD - tp->sat_green) * ws;
    return 0;
}

static int type_color(const TypeParams* tp, int y, int doy, float temp_c,
                      float daylight_h, Color* out) {
    if (!tp || !out) return -1;
    if (doy < 1 || doy > days_in_year(y)) return -2;
    if (tp->tau_hue <= 0.0f || tp->tau_sat <= 0.0f) return -3;
    if (tp->hue_end <= tp->hue_start || tp->sat_end <= tp->sat_start ||
        tp->green_end <= tp->green_start) return -4;
    return type_color_split(tp, doy, temp_c, daylight_h, out);
}

/* --- mix of the two types ---------------------------------------------- */

/* Fraction of the field that is the early type. Each type has its own
   presence window; the ratio is the normalised overlap of the two at the
   current date, so it swings from almost all early to almost all late. */
static int mix_ratio(const TypeParams* a, const TypeParams* b, int y, int doy,
                     float* out) {
    if (!a || !b || !out) return -1;
    if (doy < 1 || doy > days_in_year(y)) return -2;
    if (a->win_half <= 0.0f || b->win_half <= 0.0f) return -3;
    float jd = (float)doy;
    float wa = expf(-0.5f * powf((jd - a->win_mid) / a->win_half, 2.0f));
    float wb = expf(-0.5f * powf((jd - b->win_mid) / b->win_half, 2.0f));
    float sum = wa + wb;
    *out = sum > 1e-12f ? wa / sum : 0.5f;
    return 0;
}

/* field colour for a given early-type weight: each type's (hue, sat) pair
   is computed first, then the pairs are weighted */
static int field_color(const TypeParams* early, const TypeParams* late,
                       int y, int doy, float temp_c, float daylight_h,
                       float early_weight, Color* out) {
    if (!out) return -1;
    if (doy < 1 || doy > days_in_year(y)) return -2;
    if (early_weight < 0.0f || early_weight > 1.0f) return -5;
    Color ce, cl;
    type_color_split(early, doy, temp_c, daylight_h, &ce);
    type_color_split(late, doy, temp_c, daylight_h, &cl);
    out->hue = ce.hue * early_weight + cl.hue * (1.0f - early_weight);
    out->sat = ce.sat * early_weight + cl.sat * (1.0f - early_weight);
    return 0;
}

/* patch field: neighbouring cells can hold different ratios */
static int field_color_patches(const TypeParams* early, const TypeParams* late,
                               const WeightMap* wm, unsigned x, unsigned y_cell,
                               int y, int doy, float temp_c, float daylight_h,
                               Color* out) {
    if (!wm || !wm->weights || !out) return -1;
    if (doy < 1 || doy > days_in_year(y)) return -2;
    if (x >= wm->w || y_cell >= wm->h) return -4;
    return field_color(early, late, y, doy, temp_c, daylight_h,
                       wm->weights[y_cell * wm->w + x], out);
}

/* --- colour difference ------------------------------------------------- */

static void color_to_rgb(Color c, double* r, double* g, double* b) {
    double hue = fmod((double)c.hue, 360.0);
    if (hue < 0.0) hue += 360.0;
    double k = hue / 60.0;
    double f = k - floor(k);
    double s = c.sat, l = L_SUN;
    double p = l * (1.0 - s);
    double q = l * (1.0 - s * f);
    double t = l * (1.0 - s * (1.0 - f));
    switch ((int)k % 6) {
        case 0: *r = l; *g = t; *b = p; break;
        case 1: *r = q; *g = l; *b = p; break;
        case 2: *r = p; *g = l; *b = t; break;
        case 3: *r = p; *g = q; *b = l; break;
        case 4: *r = t; *g = p; *b = l; break;
        default: *r = l; *g = p; *b = q; break;
    }
}

static double srgb_to_linear(double c) {
    return c <= 0.04045 ? c / 12.92 : pow((c + 0.055) / 1.055, 2.4);
}

static void rgb_to_lab(double r, double g, double b, double* L, double* A,
                       double* B) {
    double rl = srgb_to_linear(r), gl = srgb_to_linear(g), bl = srgb_to_linear(b);
    double X = rl * 0.4124 + gl * 0.3576 + bl * 0.1805;
    double Y = rl * 0.2126 + gl * 0.7152 + bl * 0.0722;
    double Z = rl * 0.0193 + gl * 0.1192 + bl * 0.9505;
    double xn = X / 0.95047, yn = Y / 1.0, zn = Z / 1.08883;
    double fx = xn > 0.008856 ? cbrt(xn) : 7.787 * xn + 16.0 / 116.0;
    double fy = yn > 0.008856 ? cbrt(yn) : 7.787 * yn + 16.0 / 116.0;
    double fz = zn > 0.008856 ? cbrt(zn) : 7.787 * zn + 16.0 / 116.0;
    *L = 116.0 * fy - 16.0;
    *A = 500.0 * (fx - fy);
    *B = 200.0 * (fy - fz);
}

/* CIEDE2000 between two Lab colours; ~2.3 is the just-noticeable difference */
static double de2000_lab(double L1, double a1, double b1,
                         double L2, double a2, double b2) {
    double C1 = hypot(a1, b1), C2 = hypot(a2, b2);
    double Cb = (C1 + C2) * 0.5;
    double Cb7 = pow(Cb, 7.0);
    double G = 0.5 * (1.0 - sqrt(Cb7 / (Cb7 + pow(25.0, 7.0))));
    double a1p = (1.0 + G) * a1, a2p = (1.0 + G) * a2;
    double C1p = hypot(a1p, b1), C2p = hypot(a2p, b2);
    double h1p = atan2(b1, a1p) * 180.0 / M_PI;
    double h2p = atan2(b2, a2p) * 180.0 / M_PI;
    if (h1p < 0.0) h1p += 360.0;
    if (h2p < 0.0) h2p += 360.0;

    double dLp = L2 - L1, dCp = C2p - C1p, dhp;
    if (C1p * C2p == 0.0) dhp = 0.0;
    else if (fabs(h2p - h1p) <= 180.0) dhp = h2p - h1p;
    else if (h2p - h1p > 180.0) dhp = h2p - h1p - 360.0;
    else dhp = h2p - h1p + 360.0;
    double dHp = 2.0 * sqrt(C1p * C2p) * sin(dhp * M_PI / 360.0);

    double Lbp = (L1 + L2) * 0.5, Cbp = (C1p + C2p) * 0.5, hbp;
    if (C1p * C2p == 0.0) hbp = h1p + h2p;
    else if (fabs(h1p - h2p) <= 180.0) hbp = (h1p + h2p) * 0.5;
    else if (h1p + h2p < 360.0) hbp = (h1p + h2p + 360.0) * 0.5;
    else hbp = (h1p + h2p - 360.0) * 0.5;

    double T = 1.0 - 0.17 * cos((hbp - 30.0) * M_PI / 180.0)
             + 0.24 * cos(2.0 * hbp * M_PI / 180.0)
             + 0.32 * cos((3.0 * hbp + 6.0) * M_PI / 180.0)
             - 0.20 * cos((4.0 * hbp - 63.0) * M_PI / 180.0);
    double dtheta = 30.0 * exp(-pow((hbp - 275.0) / 25.0, 2.0));
    double Cbp7 = pow(Cbp, 7.0);
    double RC = 2.0 * sqrt(Cbp7 / (Cbp7 + pow(25.0, 7.0)));
    double SL = 1.0 + 0.015 * pow(Lbp - 50.0, 2.0) / sqrt(20.0 + pow(Lbp - 50.0, 2.0));
    double SC = 1.0 + 0.045 * Cbp;
    double SH = 1.0 + 0.015 * Cbp * T;
    double RT = -sin(2.0 * dtheta * M_PI / 180.0) * RC;
    double tL = dLp / SL, tC = dCp / SC, tH = dHp / SH;
    return sqrt(tL * tL + tC * tC + tH * tH + RT * tC * tH);
}

static int color_diff(Color a, Color b, float* dE) {
    if (!dE) return -1;
    double ar, ag, ab, br, bg, bb;
    color_to_rgb(a, &ar, &ag, &ab);
    color_to_rgb(b, &br, &bg, &bb);
    double L1, a1, b1, L2, a2, b2;
    rgb_to_lab(ar, ag, ab, &L1, &a1, &b1);
    rgb_to_lab(br, bg, bb, &L2, &a2, &b2);
    *dE = (float)de2000_lab(L1, a1, b1, L2, a2, b2);
    return 0;
}

/* --- self test --------------------------------------------------------- */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    const int Y = 2026;
    const float T = 18.0f, DL = 14.0f;   /* cool, shortening autumn days */

    /* deltaE2000 against Sharma et al. reference pairs */
    check("de2000_ref1", fabs(de2000_lab(50.0, 2.6772, -79.7751,
                                         50.0, 0.0, -82.7485) - 2.0425) < 1e-3);
    check("de2000_ref3", fabs(de2000_lab(50.0, 2.8361, -74.0200,
                                         50.0, 0.0, -82.7485) - 3.4412) < 1e-3);
    check("de2000_ident", de2000_lab(50.0, 10.0, -20.0, 50.0, 10.0, -20.0) < 1e-9);

    /* dates */
    check("doy_ok", day_of_year(Y, 3, 15) == 74);
    check("doy_leap", day_of_year(2024, 3, 1) == 61);
    check("doy_bad", day_of_year(Y, 2, 30) == -1);
    check("days_in_year", days_in_year(Y) == 365);

    /* the two processes have different time constants at one weather */
    float rate = rate_from_weather(T, DL);
    printf("rate=%.3f tau_hue=%.2f tau_sat=%.2f late_hue=%.2f late_sat=%.2f\n",
           rate, EARLY.tau_hue / rate, EARLY.tau_sat / rate,
           LATE.tau_hue / rate, LATE.tau_sat / rate);
    check("tau_eff", fabsf(rate - 1.4f) < 1e-4f);
    check("tau_differ", EARLY.tau_sat > EARLY.tau_hue * 1.5f);
    check("tau_weather", rate_from_weather(4.0f, 9.0f) <
          rate_from_weather(22.0f, 15.0f));

    /* the types' windows are offset in both seasons, early before late */
    check("windows_offset",
          EARLY.green_start < LATE.green_start &&
          EARLY.green_end < LATE.green_end &&
          EARLY.hue_start < LATE.hue_start &&
          EARLY.sat_start < LATE.sat_start &&
          EARLY.hue_end < LATE.hue_end &&
          EARLY.sat_end < LATE.sat_end);

    /* mix ratio: swings across the year, stays in range */
    float m_spring = 0.0f, m_late = 0.0f, m_bad = 0.0f;
    check("mix_spring", mix_ratio(&EARLY, &LATE, Y, 100, &m_spring) == 0);
    check("mix_late", mix_ratio(&EARLY, &LATE, Y, 330, &m_late) == 0);
    check("mix_range", m_spring > 0.9f && m_late < 0.3f);
    check("mix_bad_day", mix_ratio(&EARLY, &LATE, Y, 0, &m_bad) == -2);
    printf("mixE_spring=%.3f mixE_late=%.3f\n", m_spring, m_late);

    /* green-up: early type greens up before late */
    {
        Color e60, l60, e120, l120;
        float dE;
        type_color(&EARLY, Y, 60, T, DL, &e60);
        type_color(&LATE, Y, 60, T, DL, &l60);
        type_color(&EARLY, Y, 120, T, DL, &e120);
        type_color(&LATE, Y, 120, T, DL, &l120);
        color_diff(e60, l60, &dE);
        printf("greenup d60 E=(%.1f,%.2f) L=(%.1f,%.2f) dE=%.1f\n",
               e60.hue, e60.sat, l60.hue, l60.sat, dE);
        check("spring_offset_visible", dE > 3.0f && e60.sat > l60.sat);
        check("greens_up_to_green",
              e120.hue > 85.0f && e120.sat > 0.5f &&
              l120.hue > 85.0f && l120.sat > 0.4f);
    }

    /* summer: both types are green, so the field is near-uniform */
    {
        Color e, l, f;
        float dE;
        type_color(&EARLY, Y, 180, T, DL, &e);
        type_color(&LATE, Y, 180, T, DL, &l);
        field_color(&EARLY, &LATE, Y, 180, T, DL, 0.5f, &f);
        color_diff(e, l, &dE);
        printf("summer field=(%.1f,%.2f) dE_between=%.1f\n", f.hue, f.sat, dE);
        check("summer_near_uniform", dE < 4.0f);
    }

    /* one type through autumn: green -> yellow, saturation on a slower clock */
    Color spring, turning, dead;
    check("t_spring", type_color(&EARLY, Y, 190, T, DL, &spring) == 0);
    check("t_turning", type_color(&EARLY, Y, 240, T, DL, &turning) == 0);
    check("t_dead", type_color(&EARLY, Y, 330, T, DL, &dead) == 0);
    check("green_first", spring.hue > 85.0f && spring.sat > 0.5f);
    check("yellow_last", dead.hue > 45.0f && dead.sat < 0.15f);
    printf("spring=(%.1f,%.2f) turning=(%.1f,%.2f) dead=(%.1f,%.2f)\n",
           spring.hue, spring.sat, turning.hue, turning.sat, dead.hue, dead.sat);
    {
        float wh = (turning.hue - EARLY.hue_green) /
                   (EARLY.hue_yellow - EARLY.hue_green);
        float ws = (EARLY.sat_green - turning.sat) / (EARLY.sat_green - S_DEAD);
        printf("d240_hue_phase=%.2f sat_phase=%.2f\n", wh, ws);
        check("components_desync", wh - ws > 0.3f);
    }
    check("bad_window", type_color(&(TypeParams){ .hue_end = 1, .hue_start = 2,
          .sat_start = 0, .sat_end = 1, .green_start = 0, .green_end = 1,
          .tau_hue = 1, .tau_sat = 1 }, Y, 100, T, DL, &spring) == -4);
    check("bad_tau", type_color(&(TypeParams){ .hue_start = 0, .hue_end = 2,
          .sat_start = 0, .sat_end = 1, .green_start = 0, .green_end = 1,
          .tau_hue = 0, .tau_sat = 1 }, Y, 100, T, DL, &spring) == -3);

    /* middle state: the day the two types are equally present */
    int mid_day = 0;
    float best = 1.0f;
    for (int d = 180; d <= 320; d++) {
        float m;
        mix_ratio(&EARLY, &LATE, Y, d, &m);
        if (fabsf(m - 0.5f) < fabsf(best - 0.5f)) { best = m; mid_day = d; }
    }
    Color ce, cl, field_mid;
    type_color(&EARLY, Y, mid_day, T, DL, &ce);
    type_color(&LATE, Y, mid_day, T, DL, &cl);
    field_color(&EARLY, &LATE, Y, mid_day, T, DL, best, &field_mid);
    float dE_types = 0.0f;
    color_diff(ce, cl, &dE_types);
    printf("mid_day=%d mixE=%.3f hue=%.1f sat=%.2f "
           "early=(%.1f,%.2f) late=(%.1f,%.2f) dE_types=%.1f\n",
           mid_day, best, field_mid.hue, field_mid.sat,
           ce.hue, ce.sat, cl.hue, cl.sat, dE_types);
    check("mid_mix_even", fabsf(best - 0.5f) < 0.05f);
    check("mid_between",
          field_mid.hue > fminf(ce.hue, cl.hue) &&
          field_mid.hue < fmaxf(ce.hue, cl.hue) &&
          field_mid.sat > fminf(ce.sat, cl.sat) &&
          field_mid.sat < fmaxf(ce.sat, cl.sat));
    check("types_visible_at_mid", dE_types > 5.0f);

    /* the field's transition runs in two stages: the hue speed peaks once as
       the early type goes over and again as the late type does */
    {
        float speed[151];
        int days[151];
        int n = 0, peaks = 0, first_peak = 0, second_peak = 0;
        for (int d = 190; d <= 340; d++) {
            float ma, mb;
            mix_ratio(&EARLY, &LATE, Y, d - 3, &ma);
            mix_ratio(&EARLY, &LATE, Y, d + 3, &mb);
            Color fa, fb;
            field_color(&EARLY, &LATE, Y, d - 3, T, DL, ma, &fa);
            field_color(&EARLY, &LATE, Y, d + 3, T, DL, mb, &fb);
            speed[n] = fabsf(fb.hue - fa.hue) / 6.0f;
            days[n] = d;
            n++;
        }
        for (int i = 12; i < n - 12; i++) {
            float v = speed[i];
            int is_max = 1;
            for (int j = i - 12; j <= i + 12; j++)
                if (speed[j] > v) { is_max = 0; break; }
            if (is_max && v > 0.5f) {
                peaks++;
                if (peaks == 1) first_peak = days[i];
                if (peaks == 2) second_peak = days[i];
            }
        }
        printf("hue_peaks=%d first=%d second=%d\n", peaks, first_peak, second_peak);
        check("two_stage", peaks >= 2 && first_peak < mid_day &&
              second_peak > mid_day);
    }

    /* the reddish stage in the middle: the field hue dips below both green
       anchors before it settles on yellow */
    {
        float min_hue = 1000.0f;
        int red_day = 0;
        for (int d = mid_day; d <= 330; d++) {
            float m;
            mix_ratio(&EARLY, &LATE, Y, d, &m);
            Color c;
            field_color(&EARLY, &LATE, Y, d, T, DL, m, &c);
            if (c.hue < min_hue) { min_hue = c.hue; red_day = d; }
        }
        Color rc;
        float m;
        mix_ratio(&EARLY, &LATE, Y, red_day, &m);
        field_color(&EARLY, &LATE, Y, red_day, T, DL, m, &rc);
        printf("red_stage day=%d hue=%.1f sat=%.2f anchors=%.0f/%.0f\n",
               red_day, rc.hue, rc.sat, EARLY.hue_green, LATE.hue_green);
        check("red_stage_exists",
              min_hue < fminf(EARLY.hue_green, LATE.hue_green) - 10.0f);
    }

    /* one stored ratio for the field vs the per-patch ratio map */
    {
        enum { W = 16, H = 16 };
        static float wts[W * H];
        for (int j = 0; j < H; j++)
            for (int i = 0; i < W; i++) {
                int patch = ((i / 4) + (j / 4)) & 1;   /* two-type patches */
                float jitter = (float)((i * 37 + j * 17) % 11) / 10.0f;
                float w = (patch ? 0.85f : 0.15f) + (jitter - 0.5f) * 0.08f;
                wts[j * W + i] = w < 0.0f ? 0.0f : (w > 1.0f ? 1.0f : w);
            }
        WeightMap wm = { W, H, wts };
        double sum = 0.0;
        float worst = 0.0f;
        unsigned n = 0;
        for (int d = 190; d <= 300; d++) {
            Color single;
            field_color(&EARLY, &LATE, Y, d, T, DL, 0.5f, &single);
            for (int j = 0; j < H; j++)
                for (int i = 0; i < W; i++) {
                    Color patch;
                    if (field_color_patches(&EARLY, &LATE, &wm, i, j, Y, d,
                                            T, DL, &patch) != 0) continue;
                    float dE;
                    color_diff(single, patch, &dE);
                    sum += dE;
                    if (dE > worst) worst = dE;
                    n++;
                }
        }
        double mean = n ? sum / n : 0.0;
        printf("patch_vs_single mean_dE00=%.2f max_dE00=%.2f samples=%u\n",
               mean, worst, n);
        /* the field-level disagreement has to clear the visible bar (2.3),
           not just be nonzero */
        check("patch_visible", mean > 3.5 && worst > 6.0);
        check("patch_bounds", field_color_patches(&EARLY, &LATE, &wm, W, 0,
              Y, 200, T, DL, &field_mid) == -4);
    }

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
