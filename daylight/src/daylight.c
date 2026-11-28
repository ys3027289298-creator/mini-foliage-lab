
/* daylight: grass colour over a day, from spectrum x reflectance.

   The three-hue day (yellow morning, green noon, blue evening) is not the
   midpoint of its endpoints.  Build it from the physics:

     L(lambda) = sun(lambda, T_sun) + sky(lambda, T_sky)
     C         = integral L(lambda) * grass_reflectance(lambda) * CMF(lambda)

   then express the result in OkLab.  A two-endpoint lerp of the morning and
   evening colours misses noon by a large hue offset, because the sun's
   spectral green band peaks around 6720 K and the leaf's reflectance has a
   narrow green peak, so the product is pushed hard toward green at noon.

   Three hue offsets are reported against that two-endpoint lerp, one per
   segment of the day.  Segmenting makes the offset jump at the seams, so the
   offset field is smoothed; the price is some of the noon green. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979
#endif

#define LAM_MIN 380
#define LAM_MAX 780
#define LAM_N   (LAM_MAX - LAM_MIN + 1)

/* second radiation constant, in nm*K */
static const double C2 = 1.4388e7;

/* ---- Planck radiator, normalized to unit peak ------------- */
static double planck(double lam, double T) {
    return 1.0 / (pow(lam, 5.0) * (exp(C2 / (lam * T)) - 1.0));
}

static void planck_norm(double T, double* spd) {
    double peak = 0.0;
    for (int i = 0; i < LAM_N; i++) {
        spd[i] = planck((double)(LAM_MIN + i), T);
        if (spd[i] > peak) peak = spd[i];
    }
    if (peak > 0.0)
        for (int i = 0; i < LAM_N; i++) spd[i] /= peak;
}

/* ---- CIE 1931 two-sided Gaussian fit (Wyman, Sloan, Shirley 2013) ---- */
static double lobe(double x, double mu, double s_lo, double s_hi) {
    double s = (x < mu) ? s_lo : s_hi;
    double t = (x - mu) / s;
    return exp(-0.5 * t * t);
}

static void cie_xyz(double lam, double* X, double* Y, double* Z) {
    double x =  1.056 * lobe(lam, 599.8, 37.9, 31.0)
              +  0.362 * lobe(lam, 442.0, 16.0, 26.7)
              -  0.065 * lobe(lam, 501.1, 20.4, 26.2);
    double y =  0.821 * lobe(lam, 568.8, 46.9, 40.5)
              +  0.286 * lobe(lam, 530.9, 16.3, 31.1);
    double z =  1.217 * lobe(lam, 437.0, 11.8, 36.0)
              +  0.681 * lobe(lam, 459.0, 26.0, 13.8);
    *X = x > 0.0 ? x : 0.0;
    *Y = y > 0.0 ? y : 0.0;
    *Z = z > 0.0 ? z : 0.0;
}

/* ---- grass leaf reflectance: low blue floor, narrow green peak,
        red edge that lifts far red slightly ------------------------ */
static double grass_R(double lam) {
    double g = (lam - 550.0) / 25.0;
    double red_edge = 0.05 / (1.0 + exp(-(lam - 705.0) / 12.0));
    return 0.05 + 0.10 * exp(-0.5 * g * g) + red_edge;
}

/* ---- the day ------------------------------------------------- */
/* direct-sun CCT climbs from sunrise to noon; skylight fill is modest and
   clean at dawn, heavy and blue at dusk. */
static const double TS_RISE = 3000.0;
static const double TS_NOON = 6800.0;
static const double TS_SKY  = 13000.0;
static const double SKY_RISE = 0.06;
static const double SKY_DUSK = 0.80;
static const double SUN_P  = 0.9;

static double smoothstep(double a, double b, double x) {
    if (x <= a) return 0.0;
    if (x >= b) return 1.0;
    double u = (x - a) / (b - a);
    return u * u * (3.0 - 2.0 * u);
}

static double sun_cct(double t) {
    return TS_RISE + (TS_NOON - TS_RISE) * pow(sin(M_PI * t), SUN_P);
}

static double sky_fraction(double t) {
    return SKY_RISE + (SKY_DUSK - SKY_RISE) * smoothstep(0.35, 1.0, t);
}

/* linear sRGB of a grass patch under the light at time t, unit peak channel
   (what a shader hands to tone mapping) */
static void shade_rgb(double t, double* r, double* g, double* b) {
    double sun[LAM_N], sky[LAM_N];
    planck_norm(sun_cct(t), sun);
    planck_norm(TS_SKY, sky);
    double w = sky_fraction(t);

    double X = 0.0, Y = 0.0, Z = 0.0;
    for (int i = 0; i < LAM_N; i++) {
        double lam = (double)(LAM_MIN + i);
        double L = (1.0 - w) * sun[i] + w * sky[i];
        double q = L * grass_R(lam);
        double cx, cy, cz;
        cie_xyz(lam, &cx, &cy, &cz);
        X += q * cx;
        Y += q * cy;
        Z += q * cz;
    }
    double R =  3.2406 * X - 1.5372 * Y - 0.4986 * Z;
    double G = -0.9689 * X + 1.8758 * Y + 0.0415 * Z;
    double B =  0.0557 * X - 0.2040 * Y + 1.0570 * Z;
    double m = R; if (G > m) m = G; if (B > m) m = B;
    if (m <= 0.0) { *r = *g = *b = 0.0; return; }
    *r = R / m > 0.0 ? R / m : 0.0;
    *g = G / m > 0.0 ? G / m : 0.0;
    *b = B / m > 0.0 ? B / m : 0.0;
}

/* ---- OkLab hue ------------------------------------------------ */
static void rgb_to_oklab(double r, double g, double b, double* L, double* A, double* B) {
    double X = 0.4124564 * r + 0.3575761 * g + 0.1804375 * b;
    double Y = 0.2126729 * r + 0.7151522 * g + 0.0721750 * b;
    double Z = 0.0193339 * r + 0.1191920 * g + 0.9503041 * b;
    double l = 0.8189330101 * X + 0.3618667424 * Y - 0.1288597137 * Z;
    double m = 0.0329845436 * X + 0.9293118715 * Y + 0.0361456387 * Z;
    double s = 0.0482003018 * X + 0.2643662691 * Y + 0.6338517070 * Z;
    l = cbrt(l);
    m = cbrt(m);
    s = cbrt(s);
    *L = 0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s;
    *A = 1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s;
    *B = 0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s;
}

static double ok_hue(double r, double g, double b) {
    double L, A, B;
    rgb_to_oklab(r, g, b, &L, &A, &B);
    double h = atan2(B, A) * 180.0 / M_PI;
    return h < 0.0 ? h + 360.0 : h;
}

static double ok_chroma(double r, double g, double b) {
    double L, A, B;
    rgb_to_oklab(r, g, b, &L, &A, &B);
    return sqrt(A * A + B * B);
}

static double wrap180(double x) {
    while (x > 180.0) x -= 360.0;
    while (x <= -180.0) x += 360.0;
    return x;
}

/* ---- solar green-band share (500-570 nm of 380-780) -------- */
static double green_share_T(double T, int with_reflectance) {
    double spd[LAM_N];
    planck_norm(T, spd);
    double g = 0.0, all = 0.0;
    for (int i = 0; i < LAM_N; i++) {
        double lam = (double)(LAM_MIN + i);
        double w = with_reflectance ? grass_R(lam) : 1.0;
        double v = spd[i] * w;
        all += v;
        if (lam >= 500.0 && lam < 570.0) g += v;
    }
    return all > 0.0 ? g / all : 0.0;
}

/* ---- per-segment hue offsets vs a two-endpoint lerp -------- */
/* The two-endpoint baseline is the linear-RGB lerp of the morning and
   evening shade colours.  The offset is the OkLab hue angle the true colour
   sits above that baseline, averaged over the segment. */
static void segment_offsets(double out[3]) {
    double mr, mg, mb, er, eg, eb;
    shade_rgb(0.0, &mr, &mg, &mb);
    shade_rgb(1.0, &er, &eg, &eb);

    const double lo[3] = { 0.0, 1.0 / 3.0, 2.0 / 3.0 };
    const double hi[3] = { 1.0 / 3.0, 2.0 / 3.0, 1.0 };
    for (int s = 0; s < 3; s++) {
        double acc = 0.0;
        int n = 400;
        for (int i = 0; i <= n; i++) {
            double t = lo[s] + (hi[s] - lo[s]) * i / n;
            double tr, tg, tb;
            shade_rgb(t, &tr, &tg, &tb);
            double br = mr * (1.0 - t) + er * t;
            double bg = mg * (1.0 - t) + eg * t;
            double bb = mb * (1.0 - t) + eb * t;
            acc += wrap180(ok_hue(tr, tg, tb) - ok_hue(br, bg, bb));
        }
        out[s] = acc / (n + 1);
    }
}

/* ---- the offset field, continuous in t -------------------- */
/* mode 0: piecewise constant (jumps at the seams)
   mode 1: smoothstep blend across each seam, half-width h hours (12 h day)
   mode 2: monotone cubic (PCHIP) through the three anchor values, no seams */
typedef struct { double o[3]; int mode; double h_hours; } OffsetField;

static double offset_at(const OffsetField* f, double t) {
    double o0 = f->o[0], o1 = f->o[1], o2 = f->o[2];
    const double b1 = 1.0 / 3.0, b2 = 2.0 / 3.0;
    if (f->mode == 0)
        return t < b1 ? o0 : (t < b2 ? o1 : o2);
    if (f->mode == 1) {
        double w = f->h_hours / 12.0;
        if (w <= 0.0) return t < b1 ? o0 : (t < b2 ? o1 : o2);
        if (t <= b1 - w) return o0;
        if (t <  b1 + w) {
            double u = (t - (b1 - w)) / (2.0 * w);
            u = u * u * (3.0 - 2.0 * u);
            return o0 * (1.0 - u) + o1 * u;
        }
        if (t <= b2 - w) return o1;
        if (t <  b2 + w) {
            double u = (t - (b2 - w)) / (2.0 * w);
            u = u * u * (3.0 - 2.0 * u);
            return o1 * (1.0 - u) + o2 * u;
        }
        return o2;
    }
    /* mode 2: PCHIP through (0,o0),(0.5,o1),(1,o2) */
    const double x[3] = { 0.0, 0.5, 1.0 };
    const double y[3] = { o0, o1, o2 };
    double d0 = (y[1] - y[0]) / 0.5;
    double d1 = (y[2] - y[1]) / 0.5;
    double m0 = d0;
    double m1 = (d0 * d1 <= 0.0) ? 0.0 : 0.5 * (d0 + d1);
    double m2 = d1;
    int k = (t < 0.5) ? 0 : 1;
    double h = x[k + 1] - x[k];
    double u = (t - x[k]) / h;
    double h00 = 2.0 * u * u * u - 3.0 * u * u + 1.0;
    double h10 = u * u * u - 2.0 * u * u + u;
    double h01 = -2.0 * u * u * u + 3.0 * u * u;
    double h11 = u * u * u - u * u;
    double mk = (k == 0) ? m0 : m1;
    double mk1 = (k == 0) ? m1 : m2;
    return h00 * y[k] + h10 * h * mk + h01 * y[k + 1] + h11 * h * mk1;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* 1) the solar spectrum's green band peaks near 6720 K, and the leaf's
          reflectance nearly doubles its share */
    double peak_T = 0.0, peak = 0.0;
    for (int T = 1500; T <= 25000; T += 5) {
        double g = green_share_T((double)T, 0);
        if (g > peak) { peak = g; peak_T = (double)T; }
    }
    double g_rise = green_share_T(3000.0, 0);
    double g_noon = green_share_T(6800.0, 0);

    check("green_peak_near_6720K", fabs(peak_T - 6720.0) <= 20.0);
    check("green_peak_share", fabs(peak - 0.1959) < 0.001);
    check("green_share_rises", g_noon > g_rise * 1.4);
    check("reflectance_amplifies_green",
          green_share_T(6800.0, 1) > green_share_T(6800.0, 0) * 1.5);

    /* 2) the three segments' hue offsets vs a two-endpoint lerp */
    double off[3];
    segment_offsets(off);

    check("offset_morning_positive", off[0] > 0.0);
    check("offset_noon_positive", off[1] > 0.0);
    check("offset_evening_positive", off[2] > 0.0);
    check("offset_noon_largest",
          off[1] > off[0] + 1.0 && off[1] > off[2] + 1.0);
    check("offset_evening_smallest", off[2] < off[0]);

    /* 3) the seams the segmented field would jump across */
    double seam1 = fabs(off[1] - off[0]);
    double seam2 = fabs(off[2] - off[1]);
    check("seam_exists", seam1 > 1.0 && seam2 > 5.0);

    /* 4) smoothing: continuous field, and the noon green it costs */
    OffsetField piece = { { off[0], off[1], off[2] }, 0, 0.0 };
    OffsetField blend = { { off[0], off[1], off[2] }, 1, 1.5 };
    OffsetField wide  = { { off[0], off[1], off[2] }, 1, 3.0 };
    OffsetField pchip = { { off[0], off[1], off[2] }, 2, 0.0 };

    /* continuity: no step across the seam positions */
    double eps = 1e-6;
    check("blend_is_continuous",
          fabs(offset_at(&blend, 1.0 / 3.0 + eps) - offset_at(&blend, 1.0 / 3.0 - eps)) < 1e-3 &&
          fabs(offset_at(&blend, 2.0 / 3.0 + eps) - offset_at(&blend, 2.0 / 3.0 - eps)) < 1e-3);
    check("pchip_is_continuous",
          fabs(offset_at(&pchip, 1.0 / 3.0 + eps) - offset_at(&pchip, 1.0 / 3.0 - eps)) < 1e-3);
    check("piecewise_jumps",
          fabs(offset_at(&piece, 2.0 / 3.0 + eps) - offset_at(&piece, 2.0 / 3.0 - eps)) > 5.0);

    /* noon retention: blend loses a little, pchip loses nothing */
    double noon_piece = offset_at(&piece, 0.5);
    double noon_blend = offset_at(&blend, 0.5);
    double noon_wide  = offset_at(&wide, 0.5);
    double noon_pchip = offset_at(&pchip, 0.5);
    check("blend_at_1p5h_keeps_noon", fabs(noon_blend - noon_piece) < 1e-6);
    check("blend_costs_noon_when_wide", noon_wide < noon_piece * 0.99);
    check("blend_keeps_most_when_wide", noon_wide > noon_piece * 0.95);
    check("pchip_keeps_noon", fabs(noon_pchip - noon_piece) < 1e-6);

    printf("green_peak_cct=%.0f\n", peak_T);
    printf("green_share_peak=%.4f\n", peak);
    printf("green_share_3000K=%.4f\n", g_rise);
    printf("green_share_6800K=%.4f\n", g_noon);
    printf("offset_morning=%.2f\n", off[0]);
    printf("offset_noon=%.2f\n", off[1]);
    printf("offset_evening=%.2f\n", off[2]);
    printf("seam1=%.2f\n", seam1);
    printf("seam2=%.2f\n", seam2);
    printf("noon_offset_piecewise=%.2f\n", noon_piece);
    printf("noon_offset_blend_1p5h=%.2f\n", noon_blend);
    printf("noon_offset_blend_3p0h=%.2f\n", noon_wide);
    printf("noon_loss_pct_3p0h=%.2f\n", 100.0 * (1.0 - noon_wide / noon_piece));
    printf("noon_offset_pchip=%.2f\n", noon_pchip);
    printf("noon_loss_pchip_pct=%.2f\n", 100.0 * (1.0 - noon_pchip / noon_piece));

    /* noon colour and the angular loss expressed as an OkLab distance */
    double nr, ng, nb;
    shade_rgb(0.5, &nr, &ng, &nb);
    double chroma = ok_chroma(nr, ng, nb);
    double loss_deg = noon_piece - noon_wide;
    double dE = 2.0 * chroma * fabs(sin(loss_deg * M_PI / 360.0));
    printf("noon_chroma=%.4f\n", chroma);
    printf("noon_loss_dE_3p0h=%.5f\n", dE);
    check("noon_loss_dE_small", dE < 0.01);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
