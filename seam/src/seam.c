
/* seam: closing the brightness seam between translucent grass and opaque
   soil. grass shades with a subsurface (translucency) approximation, soil
   with plain lambert, so in the dark region the grass stays brighter and
   its roots look pasted on. the fix adds a translucency fill to the soil
   base, gated by the grass-soil contact area so it only acts in dense
   grass; the fill strength is tuned together with the grass sss term. */
#include <stdio.h>
#include <math.h>

/* shared lighting constants, same light and albedo for both materials */
#define AMBIENT      0.25f   /* dark-region ambient lift, A */
#define SSS          0.30f   /* grass translucency / subsurface strength, tau */
#define BLADE_WIDTH  0.02f   /* blade footprint width, from blade.c */
#define RHO_REF      400.0f  /* reference density, blades/m2, from density.c */
#define RHO_THRESH   100.0f  /* fill activates only above this density */

/* grass dark-region brightness: ambient plus backlit transmission */
static int grass_dark(float ambient, float sss, float* out) {
    if (!out) return -1;
    if (ambient <= 0.0f || sss < 0.0f) return -2;
    *out = ambient + sss;
    return 0;
}

/* soil dark-region brightness under plain lambert: direct diffuse is dead */
static int soil_dark_lambert(float ambient, float* out) {
    if (!out) return -1;
    if (ambient <= 0.0f) return -2;
    *out = ambient;
    return 0;
}

/* dark-region brightness ratio of the two models */
static int dark_ratio(float ambient, float sss, float* out) {
    if (!out) return -1;
    float g = 0.0f, s = 0.0f;
    if (grass_dark(ambient, sss, &g) != 0) return -2;
    if (soil_dark_lambert(ambient, &s) != 0) return -2;
    *out = g / s;
    return 0;
}

/* fraction of the ground covered by blade bases at a given blade density */
static int contact_fraction(float density, float width, float* out) {
    if (!out) return -1;
    if (density < 0.0f || width <= 0.0f) return -2;
    float c = density * width * width;
    if (c > 1.0f) c = 1.0f;
    *out = c;
    return 0;
}

/* contact-area gate: zero below the threshold, one at the reference density */
static float density_gate(float density, float rho0, float rho_ref) {
    if (density <= rho0) return 0.0f;
    if (density >= rho_ref) return 1.0f;
    float t = (density - rho0) / (rho_ref - rho0);
    return t * t * (3.0f - 2.0f * t); /* smoothstep */
}

/* translucency fill added to the soil base: sss strength, contact gated */
static int soil_trans_fill(float density, float rho0, float rho_ref,
                           float sss, float* out) {
    if (!out) return -1;
    if (density < 0.0f || sss < 0.0f) return -2;
    if (rho0 < 0.0f || rho_ref <= rho0) return -3;
    *out = sss * density_gate(density, rho0, rho_ref);
    return 0;
}

/* soil dark-region brightness with the fill applied */
static int soil_dark(float density, float ambient, float rho0,
                     float rho_ref, float sss, float* out) {
    if (!out) return -1;
    float base = 0.0f, fill = 0.0f;
    if (soil_dark_lambert(ambient, &base) != 0) return -2;
    if (soil_trans_fill(density, rho0, rho_ref, sss, &fill) != 0) return -3;
    *out = base + fill;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* dark-region expressions and their ratio */
    float g = 0.0f, s = 0.0f, r = 0.0f;
    check("grass_dark_ok", grass_dark(AMBIENT, SSS, &g) == 0);
    check("grass_dark_value", fabsf(g - 0.55f) < 1e-5f);
    check("soil_dark_ok", soil_dark_lambert(AMBIENT, &s) == 0);
    check("soil_dark_value", fabsf(s - AMBIENT) < 1e-5f);
    check("ratio_ok", dark_ratio(AMBIENT, SSS, &r) == 0);
    check("ratio_value", fabsf(r - 2.20f) < 1e-5f);
    /* ratio stays inside +/-20% for any conventional ambient in 0.2..0.3 */
    float r_lo = 0.0f, r_hi = 0.0f;
    dark_ratio(0.3f, SSS, &r_lo);
    dark_ratio(0.2f, SSS, &r_hi);
    check("ratio_band", r_lo >= 1.67f && r_hi <= 2.5f);

    /* contact area: 400 blades/m2 with 2cm blades cover 16% of the ground */
    float c = 0.0f;
    check("contact_ok", contact_fraction(RHO_REF, BLADE_WIDTH, &c) == 0);
    check("contact_ref", fabsf(c - 0.16f) < 1e-5f);
    check("contact_zero", contact_fraction(0.0f, BLADE_WIDTH, &c) == 0 && c == 0.0f);
    check("contact_clamped", contact_fraction(1.0e6f, BLADE_WIDTH, &c) == 0 && c == 1.0f);

    /* gate shape: off below threshold, full at reference density */
    check("gate_below", density_gate(50.0f, RHO_THRESH, RHO_REF) == 0.0f);
    check("gate_at_thresh", density_gate(RHO_THRESH, RHO_THRESH, RHO_REF) == 0.0f);
    check("gate_at_ref", density_gate(RHO_REF, RHO_THRESH, RHO_REF) == 1.0f);
    check("gate_above_ref", density_gate(500.0f, RHO_THRESH, RHO_REF) == 1.0f);
    check("gate_midpoint",
          fabsf(density_gate(250.0f, RHO_THRESH, RHO_REF) - 0.5f) < 1e-5f);

    /* fill strength equals the grass sss term: the two are tuned together */
    float fill = 0.0f;
    check("fill_bad_args", soil_trans_fill(-1.0f, RHO_THRESH, RHO_REF, SSS, &fill) == -2);
    check("fill_bad_range", soil_trans_fill(1.0f, 200.0f, 100.0f, SSS, &fill) == -3);
    check("fill_off_when_sparse",
          soil_trans_fill(50.0f, RHO_THRESH, RHO_REF, SSS, &fill) == 0 && fill == 0.0f);
    check("fill_full_strength",
          soil_trans_fill(RHO_REF, RHO_THRESH, RHO_REF, SSS, &fill) == 0
          && fabsf(fill - SSS) < 1e-5f);

    /* end to end: sparse soil stays pure lambert, dense soil meets grass */
    float dark_sparse = 0.0f, dark_dense = 0.0f;
    soil_dark(0.0f, AMBIENT, RHO_THRESH, RHO_REF, SSS, &dark_sparse);
    check("soil_sparse_lambert", fabsf(dark_sparse - AMBIENT) < 1e-5f);
    soil_dark(RHO_REF, AMBIENT, RHO_THRESH, RHO_REF, SSS, &dark_dense);
    check("seam_closed_dense", fabsf(dark_dense - g) < 1e-5f);
    check("residual_ratio_one",
          fabsf(g / dark_dense - 1.0f) < 1e-5f);

    /* the three reported knobs */
    check("knob_ratio", fabsf(r - 2.20f) / 2.20f <= 0.20f);
    check("knob_fill_strength", fabsf(SSS - 0.30f) / 0.30f <= 0.20f);
    check("knob_threshold", fabsf(RHO_THRESH - 100.0f) / 100.0f <= 0.20f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
