
/* blade: grass blade bending under wind, with stiffness and height. */
#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct {
    float height;
    float stiffness;   /* 0..1, higher is stiffer. For the corrected model this
                          is the stiffness of the reference (tallest) blade. */
    float width;
} Blade;

/* heights and stiffness used by the correction; see blade/README.md */
#define BLADE_H_REF   0.60f   /* tallest blade: top of the height range */
#define BLADE_H_SHORT 0.30f   /* shortest blade: half height, bottom of range */
#define BLADE_K_REF   1.00f   /* stiffness at BLADE_H_REF (normalised) */
#define BLADE_K_TOL   0.20f   /* allowed error on short-grass displacement */

/* horizontal displacement at the tip for a given wind force */
static int tip_deflection(const Blade* b, float wind, float* out) {
    if (!b || !out) return -1;
    if (b->height <= 0.0f) return -2;
    if (b->stiffness <= 0.0f) return -3;
    if (wind < 0.0f) return -4;
    /* deflection grows with the cube of height, inversely with stiffness */
    *out = wind * b->height * b->height * b->height / (3.0f * b->stiffness);
    return 0;
}

/* --- height-dependent stiffness -----------------------------------------

   delta = F h^3 / (3k) comes straight from the cantilever, but it makes a
   blade half as tall deflect 1/8 as much: short grass looks dead.  What the
   eye wants is a roughly constant *relative* bend, delta/h = const, so the
   stiffness must grow with height:

       delta = F h^3 / (3k(h))  =  C h   =>   k(h) = k_ref (h/h_ref)^2

   The quadratic in h is the nonlinear correction to the constant-stiffness
   beam.  It lowers the stiffness of short blades, which is exactly what
   makes them move.  Below h_min the stiffness is floored so it never
   collapses; the floor is also the bottom of the stiffness interval.

   Over h in [h_min, h_ref] the effective stiffness spans
   [k_ref (h_min/h_ref)^2, k_ref].                                        */
typedef struct {
    float h_ref;   /* tallest blade */
    float h_min;   /* shortest blade, and the stiffness floor */
} StiffnessModel;

/* k(h)/k_ref: quadratic in height, floored at h_min. */
static int stiffness_at_height(float h, const StiffnessModel* m, float* out) {
    if (!m || !out) return -1;
    if (m->h_ref <= 0.0f) return -2;
    if (m->h_min <= 0.0f || m->h_min > m->h_ref) return -3;
    if (h < 0.0f) return -4;
    float he = h < m->h_min ? m->h_min : h;
    float x = he / m->h_ref;
    *out = x * x;
    return 0;
}

/* tip displacement using the height-corrected stiffness */
static int corrected_tip_deflection(const Blade* b, float wind,
                                    const StiffnessModel* m, float* out) {
    if (!b || !out || !m) return -1;
    if (b->height <= 0.0f) return -2;
    if (b->stiffness <= 0.0f) return -3;
    if (wind < 0.0f) return -4;
    float kn = 0.0f;
    if (stiffness_at_height(b->height, m, &kn) != 0) return -5;
    float k = b->stiffness * kn;
    *out = wind * b->height * b->height * b->height / (3.0f * k);
    return 0;
}

/* stiffness interval over the planted height range [h_min, h_ref] */
static int stiffness_range(const StiffnessModel* m, float k_ref,
                           float* k_min, float* k_max) {
    if (!m || !k_min || !k_max) return -1;
    if (k_ref <= 0.0f) return -2;
    float lo = 0.0f, hi = 0.0f;
    if (stiffness_at_height(m->h_min, m, &lo) != 0) return -3;
    if (stiffness_at_height(m->h_ref, m, &hi) != 0) return -3;
    *k_min = k_ref * lo;
    *k_max = k_ref * hi;
    return 0;
}

/* Corrected short-grass sway relative to the tall blade.  The target is the
   constant relative bend delta_short/delta_tall = h_short/h_tall, so the
   returned error is ratio/target - 1. */
static int short_grass_sway(float h_short, float h_tall, float wind,
                            float k_ref, const StiffnessModel* m,
                            float* ratio, float* error) {
    if (!m || !ratio || !error) return -1;
    if (h_short <= 0.0f || h_tall <= 0.0f || h_short >= h_tall) return -2;
    if (wind <= 0.0f) return -3;
    Blade bs = { h_short, k_ref, 0.0f };
    Blade bt = { h_tall,  k_ref, 0.0f };
    float ds = 0.0f, dt = 0.0f;
    if (corrected_tip_deflection(&bs, wind, m, &ds) != 0) return -4;
    if (corrected_tip_deflection(&bt, wind, m, &dt) != 0) return -4;
    *ratio = ds / dt;
    *error = *ratio / (h_short / h_tall) - 1.0f;
    return 0;
}

/* With r = h_short/h_tall, the short blade's sway ratio is r^3 k_ref/k_short.
   Requiring |ratio - r| <= tol*r gives the admissible stiffness interval

       k_short/k_ref in [ r^2/(1+tol), r^2/(1-tol) ].

   This is the stiffness range the 20% budget fixes; the h^2 law sits at the
   centre of it (r^2). */
static int short_stiffness_bounds(float h_short, float h_tall, float tol,
                                  float* k_lo, float* k_hi) {
    if (!k_lo || !k_hi) return -1;
    if (h_short <= 0.0f || h_tall <= 0.0f || h_short >= h_tall) return -2;
    if (tol <= 0.0f || tol >= 1.0f) return -3;
    float r = h_short / h_tall;
    float r2 = r * r;
    *k_lo = r2 / (1.0f + tol);
    *k_hi = r2 / (1.0f - tol);
    return 0;
}

/* fraction of the blade that is bent, from the ground up */
static int bend_region(const Blade* b, float wind, float* out) {
    if (!b || !out) return -1;
    if (wind <= 0.0f) { *out = 0.0f; return 0; }
    float d = 0.0f;
    if (tip_deflection(b, wind, &d) != 0) return -2;
    float frac = d / (d + b->height);
    if (frac > 1.0f) frac = 1.0f;
    *out = frac;
    return 0;
}

/* phase offset so neighbouring blades do not bend in lockstep */
static float blade_phase(float x, float z, float wind_dir_x, float wind_dir_z, float wavelength) {
    if (wavelength <= 0.0f) return 0.0f;
    float along = x * wind_dir_x + z * wind_dir_z;
    return along / wavelength * 2.0f * M_PI;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    Blade b = { 0.4f, 0.5f, 0.02f };
    float d = 0.0f;
    check("ok", tip_deflection(&b, 1.0f, &d) == 0);
    check("positive", d > 0.0f);
    check("zero_wind", tip_deflection(&b, 0.0f, &d) == 0 && d == 0.0f);

    /* recompute d: the zero-wind case above overwrote it */
    tip_deflection(&b, 1.0f, &d);
    float d2 = 0.0f;
    Blade stiff = { 0.4f, 1.0f, 0.02f };
    tip_deflection(&stiff, 1.0f, &d2);
    check("stiffer_less", d2 < d);

    float d3 = 0.0f;
    Blade tall = { 0.8f, 0.5f, 0.02f };
    tip_deflection(&tall, 1.0f, &d3);
    check("taller_more", d3 > d * 4.0f);

    float f = 0.0f;
    check("bend_ok", bend_region(&b, 1.0f, &f) == 0);
    check("bend_between", f > 0.0f && f < 1.0f);
    bend_region(&b, 0.0f, &f);
    check("bend_zero_wind", f == 0.0f);

    check("bad_height", tip_deflection(&(Blade){0.0f, 0.5f, 0.02f}, 1.0f, &d) == -2);
    check("bad_stiffness", tip_deflection(&(Blade){0.4f, 0.0f, 0.02f}, 1.0f, &d) == -3);
    check("bad_wind", tip_deflection(&b, -1.0f, &d) == -4);

    check("phase_zero_at_origin", fabsf(blade_phase(0, 0, 1, 0, 2.0f)) < 1e-5f);
    check("phase_one_wavelength",
          fabsf(blade_phase(2.0f, 0, 1, 0, 2.0f) - 2.0f * M_PI) < 1e-4f);

    /* --- height-dependent stiffness correction --- */
    StiffnessModel m = { BLADE_H_REF, BLADE_H_SHORT };
    const float k_ref = BLADE_K_REF;
    const float wind = 1.0f;

    /* the raw beam gives 3/8 of the tall blade for half the height; the
       correction restores the constant relative bend, ratio 1/2 */
    Blade s = { BLADE_H_SHORT, k_ref, 0.0f };
    Blade t = { BLADE_H_REF,  k_ref, 0.0f };
    float d_raw_s = 0.0f, d_raw_t = 0.0f;
    tip_deflection(&s, wind, &d_raw_s);
    tip_deflection(&t, wind, &d_raw_t);
    check("raw_beam_short_dead", fabsf(d_raw_s / d_raw_t - 0.125f) < 1e-5f);

    float d_s = 0.0f, d_t = 0.0f;
    check("corr_short_ok", corrected_tip_deflection(&s, wind, &m, &d_s) == 0);
    check("corr_tall_ok",  corrected_tip_deflection(&t, wind, &m, &d_t) == 0);
    check("corr_short_moves", d_s > d_raw_s);
    check("corr_relative_bend", fabsf(d_s / d_t - 0.5f) < 1e-5f);

    /* monotonic: stiffer with height */
    float k_lo_h = 0.0f, k_hi_h = 0.0f;
    stiffness_at_height(BLADE_H_SHORT, &m, &k_lo_h);
    stiffness_at_height(BLADE_H_REF,   &m, &k_hi_h);
    check("stiffness_rises", k_lo_h < k_hi_h);
    float k_floor = 0.0f, k_at_min = 0.0f;
    check("stiffness_floor_ok", stiffness_at_height(0.05f, &m, &k_floor) == 0 &&
                                stiffness_at_height(BLADE_H_SHORT, &m, &k_at_min) == 0);
    check("stiffness_floor", k_floor == k_at_min);

    /* stiffness interval at the normalised reference stiffness */
    float k_min = 0.0f, k_max = 0.0f;
    check("range_ok", stiffness_range(&m, k_ref, &k_min, &k_max) == 0);
    check("range_values", fabsf(k_min - 0.25f) < 1e-5f &&
                          fabsf(k_max - 1.00f) < 1e-5f);

    /* short-grass sway error against the target h_short/h_tall, both the
       adopted model and the interval the 20% budget fixes */
    float ratio = 0.0f, err = 0.0f;
    check("sway_ok", short_grass_sway(BLADE_H_SHORT, BLADE_H_REF, wind,
                                      k_ref, &m, &ratio, &err) == 0);
    check("sway_ratio_half", fabsf(ratio - 0.5f) < 1e-5f);
    check("sway_error_under_tol", fabsf(err) <= BLADE_K_TOL);

    float kb_lo = 0.0f, kb_hi = 0.0f;
    check("bounds_ok", short_stiffness_bounds(BLADE_H_SHORT, BLADE_H_REF,
                                              BLADE_K_TOL, &kb_lo, &kb_hi) == 0);
    /* hitting either stiffness bound, the displacement error is exactly the
       tolerance.  The raw beam gives ratio r^3, the corrected one r^3*k_ref/k. */
    check("bound_lo_err", fabsf((0.125f / kb_lo) / 0.5f - 1.0f - BLADE_K_TOL) < 1e-5f);
    check("bound_hi_err", fabsf((0.125f / kb_hi) / 0.5f - 1.0f + BLADE_K_TOL) < 1e-5f);

    check("bad_model_ref", stiffness_at_height(0.4f, &(StiffnessModel){0.0f, 0.1f}, &d_s) == -2);
    check("bad_model_min", stiffness_at_height(0.4f, &(StiffnessModel){0.6f, 0.7f}, &d_s) == -3);
    check("bad_h", stiffness_at_height(-1.0f, &m, &d_s) == -4);
    check("bad_sway_order", short_grass_sway(0.6f, 0.3f, wind, k_ref, &m, &ratio, &err) == -2);

    printf("k_short=%.3f\n", k_min);
    printf("k_tall=%.3f\n", k_max);
    printf("k_lo_bound=%.3f\n", kb_lo);
    printf("k_hi_bound=%.3f\n", kb_hi);
    printf("short_tip_raw=%.4f\n", d_raw_s);
    printf("short_tip_corrected=%.4f\n", d_s);
    printf("tall_tip_corrected=%.4f\n", d_t);
    printf("short_sway_ratio=%.4f\n", ratio);
    printf("short_sway_error=%.4f\n", err);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
