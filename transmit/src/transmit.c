
/* transmit: light transmitted through a grass blade.
 *
 * Two pieces:
 *   1. absorption spectrum  a(lambda) and Beer-Lambert transmittance
 *      T(lambda, d) = exp(-a(lambda) d), so colour is set by leaf
 *      thickness, not by a hand-picked tint. Chlorophyll eats red and
 *      blue, green leaks through.
 *   2. angular term         front-lit view ~ 0, back-lit view strongest,
 *      f = clamp(-V . L, 0, 1)^power (the game term) plus a path-length
 *      slab variant.
 * Plus a CIE 1931 integration that turns the transmitted spectrum into
 * xy chromaticity and sRGB so the green cast is measurable, not asserted.
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* ------------------------------------------------------------------ */
/* absorption spectrum                                                 */
/* ------------------------------------------------------------------ */

typedef struct {
    float a_base;       /* broadband absorption, mm^-1                */
    float a_blue;       /* chlorophyll Soret band peak, mm^-1         */
    float a_red;        /* chlorophyll Q band peak, mm^-1             */
    float w_blue;       /* Gaussian width of Soret band, nm           */
    float w_red;        /* Gaussian width of Q band, nm               */
    float lam_blue;     /* Soret band centre, nm                      */
    float lam_red;      /* Q band centre, nm                          */
} LeafOptics;

/* coefficients chosen so a 0.30 mm blade sits in the measured leaf
 * range: green ~0.15 transmittance, red/blue a few percent. */
static LeafOptics leaf_default(void) {
    LeafOptics o;
    o.a_base   = 5.5f;
    o.a_blue   = 13.0f;
    o.a_red    = 13.0f;
    o.w_blue   = 35.0f;
    o.w_red    = 55.0f;      /* broad Q band: also eats orange, else
                                transmitted light looks olive-yellow */
    o.lam_blue = 440.0f;
    o.lam_red  = 660.0f;
    return o;
}

/* absorption coefficient at wavelength lambda (nm), per mm */
static float absorption(const LeafOptics* o, float lambda) {
    float db = (lambda - o->lam_blue) / o->w_blue;
    float dr = (lambda - o->lam_red)  / o->w_red;
    return o->a_base
         + o->a_blue * expf(-db * db)
         + o->a_red  * expf(-dr * dr);
}

/* Beer-Lambert transmittance through thickness d_mm at lambda */
static int transmittance(const LeafOptics* o, float lambda, float d_mm, float* out) {
    if (!o || !out) return -1;
    if (d_mm <= 0.0f) return -2;
    if (lambda < 380.0f || lambda > 780.0f) return -3;
    *out = expf(-absorption(o, lambda) * d_mm);
    return 0;
}

/* mean transmittance over a wavelength band (inclusive trapezoid) */
static float band_transmittance(const LeafOptics* o, float lo, float hi,
                                float step, float d_mm) {
    float sum = 0.0f;
    int n = 0;
    for (float lam = lo; lam <= hi + 1e-4f; lam += step) {
        float t = 0.0f;
        transmittance(o, lam, d_mm, &t);
        sum += t;
        n++;
    }
    return n ? sum / (float)n : 0.0f;
}

/* ------------------------------------------------------------------ */
/* angular term                                                        */
/* ------------------------------------------------------------------ */

/* game term: f(theta) = clamp(-V.L, 0, 1)^power.
 * theta is the angle between the view direction V and the direction
 * the light travels toward, L. theta=180 deg (looking into the light,
 * blade back-lit) -> 1; theta=0 (light behind the viewer) -> 0. */
static int transmission_term(float vx, float vy, float vz,
                             float lx, float ly, float lz,
                             float power, float* out) {
    if (!out) return -1;
    if (power < 0.0f) return -2;
    float vl = vx * lx + vy * ly + vz * lz;
    float back = -vl;                       /* >0 only when back-lit */
    if (back <= 0.0f) { *out = 0.0f; return 0; }
    if (back > 1.0f) back = 1.0f;
    *out = powf(back, power);
    return 0;
}

/* physically motivated slab variant: front-zero, peak at theta=180,
 * and grazing paths are dimmed because they travel a longer chord
 * through the leaf, d_eff = d / max(-V.L, eps). */
static int slab_transmission(const LeafOptics* o,
                             float vx, float vy, float vz,
                             float lx, float ly, float lz,
                             float d_mm, float* out) {
    if (!o || !out) return -1;
    if (d_mm <= 0.0f) return -2;
    float back = -(vx * lx + vy * ly + vz * lz);
    if (back <= 0.0f) { *out = 0.0f; return 0; }
    if (back > 1.0f) back = 1.0f;
    float d_eff = d_mm / back;              /* chord length through slab */
    *out = expf(-o->a_base * d_eff);        /* broadband; spectral version
                                               reuses transmittance() */
    return 0;
}

/* ------------------------------------------------------------------ */
/* spectrum -> colour (CIE 1931, Wyman multi-lobe Gaussian fit)        */
/* ------------------------------------------------------------------ */

static float gauss(float x, float mu, float s1, float s2) {
    float d = x - mu;
    float s = d < 0.0f ? s1 : s2;
    return expf(-0.5f * d * d / (s * s));
}

static float cmf_x(float l) {
    return 0.362f * gauss(l, 442.0f, 16.0f, 26.7f)
         + 1.056f * gauss(l, 599.8f, 37.9f, 31.0f)
         - 0.065f * gauss(l, 501.1f, 19.0f, 26.2f);
}
static float cmf_y(float l) {
    return 0.821f * gauss(l, 568.8f, 46.9f, 40.5f)
         + 0.286f * gauss(l, 530.9f, 16.3f, 31.1f);
}
static float cmf_z(float l) {
    return 1.217f * gauss(l, 437.0f, 11.8f, 36.0f)
         + 0.681f * gauss(l, 459.0f, 26.0f, 13.8f);
}

/* integrate transmitted spectrum against equal-energy white into XYZ,
 * then normalise so a non-absorbing slab maps to (1,1,1) */
static int transmitted_xyz(const LeafOptics* o, float d_mm,
                           float* X, float* Y, float* Z) {
    if (!o || !X || !Y || !Z) return -1;
    if (d_mm <= 0.0f) return -2;
    const float step = 5.0f;
    float sx = 0.0f, sy = 0.0f, sz = 0.0f;
    float wx = 0.0f, wy = 0.0f, wz = 0.0f;
    for (float lam = 380.0f; lam <= 780.0f + 1e-4f; lam += step) {
        float t = 0.0f;
        transmittance(o, lam, d_mm, &t);
        sx += t * cmf_x(lam); sy += t * cmf_y(lam); sz += t * cmf_z(lam);
        wx += cmf_x(lam);     wy += cmf_y(lam);     wz += cmf_z(lam);
    }
    *X = sx / wx; *Y = sy / wy; *Z = sz / wz;
    return 0;
}

/* XYZ (white-normalised) -> linear sRGB, matrix from sRGB spec */
static void xyz_to_rgb(float X, float Y, float Z, float* r, float* g, float* b) {
    *r =  3.2406f * X - 1.5372f * Y - 0.4986f * Z;
    *g = -0.9689f * X + 1.8758f * Y + 0.0415f * Z;
    *b =  0.0557f * X - 0.2040f * Y + 1.0570f * Z;
    if (*r < 0.0f) *r = 0.0f;
    if (*g < 0.0f) *g = 0.0f;
    if (*b < 0.0f) *b = 0.0f;
}

static float srgb_gamma(float c) {
    return c <= 0.0031308f ? 12.92f * c
                           : 1.055f * powf(c, 1.0f / 2.4f) - 0.055f;
}

/* ------------------------------------------------------------------ */
/* self test                                                           */
/* ------------------------------------------------------------------ */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    LeafOptics o = leaf_default();
    const float d = 0.30f;            /* typical thin blade, mm */
    float t = 0.0f;

    /* --- Beer-Lambert basics ------------------------------------- */
    check("ok", transmittance(&o, 550.0f, d, &t) == 0);
    check("range", t > 0.0f && t < 1.0f);
    check("bad_thickness", transmittance(&o, 550.0f, 0.0f, &t) == -2);
    check("bad_lambda", transmittance(&o, 900.0f, d, &t) == -3);

    float t1 = 0.0f, t2 = 0.0f;
    transmittance(&o, 550.0f, 0.20f, &t1);
    transmittance(&o, 550.0f, 0.40f, &t2);
    check("thicker_dimmer", t2 < t1);

    /* green must beat red and blue at the same thickness */
    float tg = 0.0f, tr = 0.0f, tb = 0.0f;
    transmittance(&o, 550.0f, d, &tg);
    transmittance(&o, 660.0f, d, &tr);
    transmittance(&o, 440.0f, d, &tb);
    check("green_dominates", tg > tr && tg > tb);

    /* --- angular term -------------------------------------------- */
    /* L = (0,0,-1): light travels away from the viewer. A back-lit
     * view looks into the light, so V = -L = (0,0,+1). */
    float f = -1.0f;
    check("term_ok", transmission_term(0, 0, 1, 0, 0, -1, 1.0f, &f) == 0);
    check("backlit_peak", fabsf(f - 1.0f) < 1e-5f);

    transmission_term(0, 0, -1, 0, 0, -1, 1.0f, &f);   /* front-lit, V=L */
    check("frontlit_zero", f == 0.0f);
    check("bad_power", transmission_term(0, 0, 1, 0, 0, -1, -1.0f, &f) == -2);

    /* theta = angle between V and L. The term is identically zero over
     * the whole front hemisphere (theta <= 90 deg); on the back
     * hemisphere V(theta) = (0, -sin theta, -cos theta). */
    float f30 = 0.0f, f60 = 0.0f, f90 = 0.0f, f135 = 0.0f;
    transmission_term(0, -sinf(M_PI/6),  -cosf(M_PI/6),  0, 0, -1, 1.0f, &f30);
    transmission_term(0, -sinf(M_PI/3),  -cosf(M_PI/3),  0, 0, -1, 1.0f, &f60);
    transmission_term(0, -1,               0,              0, 0, -1, 1.0f, &f90);
    transmission_term(0, -sinf(3*M_PI/4), -cosf(3*M_PI/4), 0, 0, -1, 1.0f, &f135);
    check("front_hemisphere_zero", f30 == 0.0f && f60 == 0.0f && f90 == 0.0f);
    check("back_hemisphere_rise", 0.0f < f135 && f135 < 1.0f);

    float fs = 0.0f;
    check("slab_ok", slab_transmission(&o, 0, 0, 1, 0, 0, -1, d, &fs) == 0);
    check("slab_peak", fs > 0.0f && fs <= 1.0f);
    slab_transmission(&o, 0, 0, -1, 0, 0, -1, d, &fs);
    check("slab_front_zero", fs == 0.0f);

    /* --- reported numbers ---------------------------------------- */
    printf("\n-- transmittance (Beer-Lambert) --\n");
    const float dths[3] = { 0.20f, 0.30f, 0.40f };
    for (int k = 0; k < 3; k++) {
        float dd = dths[k];
        float l440 = 0.0f, l550 = 0.0f, l660 = 0.0f;
        transmittance(&o, 440.0f, dd, &l440);
        transmittance(&o, 550.0f, dd, &l550);
        transmittance(&o, 660.0f, dd, &l660);
        printf("d=%.2fmm  T440=%.4f  T550=%.4f  T660=%.4f  "
               "bandB=%.4f bandG=%.4f bandR=%.4f\n",
               dd, l440, l550, l660,
               band_transmittance(&o, 430, 470, 5.0f, dd),
               band_transmittance(&o, 520, 570, 5.0f, dd),
               band_transmittance(&o, 630, 680, 5.0f, dd));
    }

    float f120 = 0.0f, f150 = 0.0f;
    transmission_term(0, -sinf(2*M_PI/3), -cosf(2*M_PI/3), 0, 0, -1, 1.0f, &f120);
    transmission_term(0, -sinf(5*M_PI/6), -cosf(5*M_PI/6), 0, 0, -1, 1.0f, &f150);
    printf("\n-- angular term f(theta) = clamp(-V.L,0,1)^power, power=1 --\n");
    printf("theta:  0(front)  30    60    90      120    135    150   180(back)\n");
    printf("f:      %.4f   %.4f %.4f %.4f  %.4f %.4f %.4f %.4f\n",
           0.0f, f30, f60, f90, f120, f135, f150, 1.0f);
    printf("strongest at theta=180 deg (looking into the light), f=1.0000; "
           "front hemisphere f=0\n");

    printf("\n-- transmitted colour cast, d=%.2f mm, equal-energy white --\n", d);
    float X = 0.0f, Y = 0.0f, Z = 0.0f;
    transmitted_xyz(&o, d, &X, &Y, &Z);
    float x = X / (X + Y + Z), y = Y / (X + Y + Z);
    float r = 0.0f, g = 0.0f, b = 0.0f;
    xyz_to_rgb(X, Y, Z, &r, &g, &b);
    float rB = band_transmittance(&o, 430, 470, 5.0f, d);
    float gB = band_transmittance(&o, 520, 570, 5.0f, d);
    float rbB = band_transmittance(&o, 630, 680, 5.0f, d);
    printf("xy=(%.4f, %.4f)  white=(0.3333,0.3333)  dxy=(%+.4f,%+.4f)\n",
           x, y, x - 1.0f/3.0f, y - 1.0f/3.0f);
    printf("linear sRGB: R=%.4f G=%.4f B=%.4f  ratios G/R=%.2f G/B=%.2f\n",
           r, g, b, g / r, g / b);
    printf("band means: blue=%.4f green=%.4f red=%.4f  (green/red=%.1fx)\n",
           rB, gB, rbB, gB / rbB);
    printf("gamma sRGB: R=%.4f G=%.4f B=%.4f -> #%02X%02X%02X\n",
           srgb_gamma(r), srgb_gamma(g), srgb_gamma(b),
           (int)(srgb_gamma(r) * 255.0f + 0.5f),
           (int)(srgb_gamma(g) * 255.0f + 0.5f),
           (int)(srgb_gamma(b) * 255.0f + 0.5f));
    /* green region of the chromaticity diagram: below the white point
     * in x, well above it in y; and green dominates both channels */
    check("cast_green_chromaticity",
          (x - 1.0f/3.0f) < -0.01f && (y - 1.0f/3.0f) > 0.15f);
    check("cast_green_rgb", g > 3.0f * r && g > 3.0f * b);

    printf("\nall_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
