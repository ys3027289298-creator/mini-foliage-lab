
/* flood: grass response to inundation.
   Three independent effects, each its own formula and its own time constant:
     bend  - lean angle from buoyancy/drag ratio            (minutes)
     color - darkening from water absorption + scattering   (seconds)
     sway  - period prolongation from fluid drag/inertia    (milliseconds)
   rho_water / rho_air ~ 833 is the single number behind sway. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

#define RHO_WATER 1000.0f
#define RHO_AIR     1.2f
#define GRAVITY     9.81f

/* reference blade (matches blade module: 0.4 m tall, 2 cm wide) */
#define BLADE_L       0.40f
#define BLADE_W       0.02f
#define BLADE_T       0.0003f
#define BLADE_RHO     700.0f          /* air-filled bulk density */
#define BLADE_E       1.0e8f          /* effective modulus, turgid grass */
#define C_DRAG        1.0f            /* flat plate normal to flow */
#define C_ADDED       1.0f            /* added-mass coefficient, flat plate */
#define MODAL_FACTOR  0.2427f         /* first cantilever mode, integral of phi^2 */

/* moderate overland flow through dense grass */
#define MANNING_N     0.10f
#define SLOPE         3.0e-4f

/* moderately turbid floodwater: per-channel attenuation 1/m (absorb + scatter) */
#define K_RED         2.5f
#define K_GREEN       1.0f
#define K_BLUE        0.6f
#define WET_FACTOR    0.9f            /* wet cuticle loses ~10% to index matching */

/* depth-averaged velocity, Manning equation, m/s */
static int flow_speed(float depth, float* out) {
    if (depth <= 0.0f) return -1;
    *out = powf(depth, 2.0f / 3.0f) * sqrtf(SLOPE) / MANNING_N;
    return 0;
}

/* ---- 1. bend --------------------------------------------------------------
   Moments about the base for a rigid blade over the submerged length ell:
     drag overturning  M_D = 1/4 rho_w C_D w ell^2 v^2          (x cos theta)
     buoyancy righting M_B = 1/2 (rho_w-rho_s) g A ell^2        (x sin theta)
     elastic righting  M_E = k_t theta,  k_t = EI/L
   Solve M_D cos(theta) = M_B sin(theta) + k_t theta by Newton.
   Lean is set by the buoyancy/drag ratio; elastic stiffness matters only at
   small deflection. Returns radians. */
static int bend_angle(float depth, float* out) {
    if (depth <= 0.0f) return -1;
    if (!out) return -2;

    float ell = fminf(depth, BLADE_L);
    float v = 0.0f;
    if (flow_speed(depth, &v) != 0) return -3;

    float area = BLADE_W * BLADE_T;
    float inertia = BLADE_W * BLADE_T * BLADE_T * BLADE_T / 12.0f;
    float k_t = BLADE_E * inertia / BLADE_L;

    float m_drag = 0.25f * RHO_WATER * C_DRAG * BLADE_W * ell * ell * v * v;
    float m_buoy = 0.5f * (RHO_WATER - BLADE_RHO) * GRAVITY * area * ell * ell;

    /* start from the drag/buoyancy ratio, then Newton on the full balance */
    float theta = atan2f(m_drag, m_buoy + k_t);
    if (theta > M_PI / 2.0f) theta = M_PI / 2.0f;
    for (int i = 0; i < 64; i++) {
        float f = m_drag * cosf(theta) - m_buoy * sinf(theta) - k_t * theta;
        float fp = -m_drag * sinf(theta) - m_buoy * cosf(theta) - k_t;
        float next = theta - f / fp;
        if (next < 0.0f) next = 0.0f;
        if (next > M_PI / 2.0f) next = M_PI / 2.0f;
        if (fabsf(next - theta) < 1.0e-8f) { theta = next; break; }
        theta = next;
    }
    *out = theta;
    return 0;
}

/* ---- 2. color -------------------------------------------------------------
   Light goes down to the blade and back up, path 2h. Beer-Lambert per channel,
   plus the wet-cuticle factor. Returns the retained reflectance fraction
   (1.0 = dry colour, smaller = darker). */
static int color_ratio(float depth, float* red, float* green, float* blue, float* luminance) {
    if (depth <= 0.0f) return -1;
    if (!red || !green || !blue || !luminance) return -2;
    float path = 2.0f * depth;
    *red   = WET_FACTOR * expf(-K_RED   * path);
    *green = WET_FACTOR * expf(-K_GREEN * path);
    *blue  = WET_FACTOR * expf(-K_BLUE  * path);
    /* Rec. 709 luminance weights */
    *luminance = 0.2126f * (*red) + 0.7152f * (*green) + 0.0722f * (*blue);
    return 0;
}

/* ---- 3. sway --------------------------------------------------------------
   Submerged length picks up added mass m_a = C_a rho_w pi w^2/4 per metre and
   quadratic drag, linearised around oscillation amplitude u0.
     m_eff(phi) = m0 + modal * m_a' * (phi L),  phi = submerged fraction
     zeta = c / (2 sqrt(k m_eff)),  c = 1/2 rho_w C_D w (phi L) 8/(3pi) u0
   Period relative to the same blade in air:
     T/T_air = sqrt(m_eff/m0) / sqrt(1-zeta^2).
   Returns zeta separately: zeta >= 1 means the blade no longer oscillates and
   relaxes instead, so the period ratio is only meaningful below 1. */
static int sway_response(float depth, float amplitude, float* period_ratio, float* zeta_out) {
    if (depth <= 0.0f || amplitude <= 0.0f) return -1;
    if (!period_ratio || !zeta_out) return -2;

    float area = BLADE_W * BLADE_T;
    float inertia = BLADE_W * BLADE_T * BLADE_T * BLADE_T / 12.0f;
    float k_bend = 3.0f * BLADE_E * inertia / (BLADE_L * BLADE_L * BLADE_L);

    float mass_p = BLADE_RHO * area;                                   /* kg/m */
    float added_p = C_ADDED * RHO_WATER * M_PI * BLADE_W * BLADE_W / 4.0f;
    float m0 = MODAL_FACTOR * mass_p * BLADE_L;                        /* in air */

    float phi = fminf(depth, BLADE_L) / BLADE_L;
    float ell = phi * BLADE_L;
    float m_eff = m0 + MODAL_FACTOR * added_p * ell;

    float c = 0.5f * RHO_WATER * C_DRAG * BLADE_W * ell
            * (8.0f / (3.0f * M_PI)) * amplitude;
    float zeta = c / (2.0f * sqrtf(k_bend * m_eff));
    *zeta_out = zeta;
    if (zeta >= 1.0f) { *period_ratio = -1.0f; return 1; }             /* overdamped */
    *period_ratio = sqrtf(m_eff / m0) / sqrtf(1.0f - zeta * zeta);
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* --- bend: monotone with depth, within 0..90 deg, bad input rejected --- */
    float t_prev = -1.0f;
    int mono = 1;
    for (int i = 0; i < 3; i++) {
        float h = (float[]){0.03f, 0.10f, 0.30f}[i];
        float theta = 0.0f;
        int rc = bend_angle(h, &theta);
        check("bend_ok", rc == 0);
        check("bend_range", theta >= 0.0f && theta < M_PI / 2.0f);
        if (theta < t_prev) mono = 0;
        t_prev = theta;
        if (i == 0) check("bend_shallow_small", theta < 0.25f);        /* ~4 deg */
        if (i == 2) check("bend_deep_leaning", theta > 1.0f);          /* >57 deg */
    }
    check("bend_monotone", mono);
    float bad = 0.0f;
    check("bend_bad_depth", bend_angle(0.0f, &bad) == -1);

    /* --- color: darker with depth; reference table within 20% --- */
    float expect_lum[3] = {0.83f, 0.70f, 0.44f};
    for (int i = 0; i < 3; i++) {
        float h = (float[]){0.03f, 0.10f, 0.30f}[i];
        float r = 0.0f, g = 0.0f, b = 0.0f, lum = 0.0f;
        int rc = color_ratio(h, &r, &g, &b, &lum);
        check("color_ok", rc == 0);
        check("color_below_dry", lum < 1.0f && r > 0.0f);
        check("color_red_fades_first", r < g);                         /* red attenuates most */
        check("color_table_20pct", fabsf(lum - expect_lum[i]) < 0.2f * expect_lum[i]);
    }
    float r2, g2, b2, l2;
    check("color_bad_depth", color_ratio(-1.0f, &r2, &g2, &b2, &l2) == -1);

    /* --- sway: slower with depth; period prolongation table within 20% --- */
    float expect_T[3] = {2.6f, 4.7f, 9.2f};
    for (int i = 0; i < 3; i++) {
        float h = (float[]){0.03f, 0.10f, 0.30f}[i];
        float ratio = 0.0f, zeta = 0.0f;
        int rc = sway_response(h, 0.001f, &ratio, &zeta);
        check("sway_ok", rc == 0);
        check("sway_slower_than_air", ratio > 1.0f);
        check("sway_table_20pct", fabsf(ratio - expect_T[i]) < 0.2f * expect_T[i]);
    }
    float ratio = 0.0f, zeta = 0.0f;
    check("sway_bad_amp", sway_response(0.1f, 0.0f, &ratio, &zeta) == -1);
    /* large amplitude pushes the blade into overdamped relaxation */
    int rc = sway_response(0.30f, 0.01f, &ratio, &zeta);
    check("sway_overdamped_flag", rc == 1 && zeta >= 1.0f);

    /* the 800x density fact: added mass per metre dwarfs structural mass */
    float area = BLADE_W * BLADE_T;
    float added_p = C_ADDED * RHO_WATER * M_PI * BLADE_W * BLADE_W / 4.0f;
    float mass_p = BLADE_RHO * area;
    check("density_ratio_800x", RHO_WATER / RHO_AIR > 700.0f && RHO_WATER / RHO_AIR < 900.0f);
    check("added_mass_dominates", added_p / mass_p > 50.0f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
