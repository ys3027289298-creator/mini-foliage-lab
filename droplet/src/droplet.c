
/* droplet: rain drops on a leaf. A drop is not a white highlight: it is a
   spherical-cap water lens that refracts the leaf behind it. The contact
   angle comes from surface energies (Wenzel form over rough cuticle), the
   angle fixes the cap's curvature radius, and the radius together with the
   angle fixes the refraction offset used to sample the background texture. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

#define DROP_N_WATER   1.333333f   /* refractive index of water (air = 1) */
#define DROP_N_INV     (1.0f / DROP_N_WATER)
/* Wenzel roughness factor for the leaf patches handled by this module:
   true area over projected area. r = 1 is an atomically smooth cuticle. */
#define DROP_WENZEL_R  2.2f
/* closed-form fast-path coefficients, least-squares fit against exact Snell
   tracing over 30..85 deg; stays within 10% on the module's 40..70 deg range */
#define DROP_FAST_B    0.0806f
#define DROP_FAST_C    0.0890f

/* Young contact angle (radians) from surface energies, all in energy/area.
   gamma_sv: solid-vapour, gamma_sl: solid-liquid, gamma_lv: liquid-vapour. */
static int young_cos(float gamma_sv, float gamma_sl, float gamma_lv, float* out) {
    if (gamma_lv <= 0.0f) return -1;
    float c = (gamma_sv - gamma_sl) / gamma_lv;
    if (c < -1.0f) c = -1.0f;
    if (c > 1.0f) c = 1.0f;
    *out = c;
    return 0;
}

/* contact angle (radians) at one leaf spot. Smooth spots use Young's angle
   directly; rough spots amplify the wetting trend through Wenzel's factor, so
   a hydrophilic cuticle flattens the drop into a thin cap on rough patches. */
static int contact_angle(float gamma_sv, float gamma_sl, float gamma_lv,
                         float roughness, float* out) {
    if (roughness < 1.0f) return -2;
    float cy = 0.0f;
    if (young_cos(gamma_sv, gamma_sl, gamma_lv, &cy) != 0) return -1;
    float cw = roughness * cy;
    if (cw < -1.0f) cw = -1.0f;
    if (cw > 1.0f) cw = 1.0f;
    *out = acosf(cw);
    return 0;
}

/* spherical-cap geometry from footprint radius a (the contact circle on the
   leaf) and contact angle theta: curvature radius R, cap height h, and the
   centre height zc of the parent sphere (leaf plane is z = 0). */
static int cap_geometry(float a, float theta, float* R, float* h, float* zc) {
    if (a <= 0.0f) return -1;
    if (theta <= 0.0f || theta >= M_PI) return -2;
    float s = sinf(theta);
    float radius = a / s;
    *R = radius;
    *h = a * tanf(theta * 0.5f);
    *zc = -radius * cosf(theta);
    return 0;
}

/* exact Snell refraction of one camera ray entering the cap. The camera ray
   travels straight down and hits the surface at normal tilt alpha; it bends
   toward the normal inside the water and reaches the leaf plane at a smaller
   radius. Returns the inward offset rho - hit_rho, always >= 0 for a cap. */
static int trace_offset(float a, float theta, float alpha, float* out) {
    if (alpha < 0.0f || alpha > theta) return -3;
    float R = 0.0f, h = 0.0f, zc = 0.0f;
    if (cap_geometry(a, theta, &R, &h, &zc) != 0) return -1;
    float ca = cosf(alpha), sa = sinf(alpha);
    if (sa > DROP_N_WATER) return -4;                 /* total internal path */
    float beta = asinf(sa / DROP_N_WATER);
    float cb = cosf(beta);
    /* vector Snell: t = eta*i + (eta*cos_i - cos_t)*n, i = (0,-1) downward,
       outward normal n = (sin alpha, cos alpha); eta = n_air/n_water */
    float f = DROP_N_INV * ca - cb;
    float tx = f * sa;
    float tz = -DROP_N_INV + f * ca;
    float z_entry = R * (ca - cosf(theta));           /* surface height there */
    float travel = z_entry / (-tz);                   /* down to z = 0 */
    *out = -travel * tx;                               /* inward shift */
    return 0;
}

/* largest refraction offset across the whole cap, by ternary search on alpha.
   d(0) = d(theta) = 0 with a single maximum in between. */
static int max_offset(float a, float theta, float* out) {
    float lo = 0.0f, hi = theta;
    for (int i = 0; i < 64; i++) {
        float m1 = lo + (hi - lo) / 3.0f;
        float m2 = hi - (hi - lo) / 3.0f;
        float d1 = 0.0f, d2 = 0.0f;
        if (trace_offset(a, theta, m1, &d1) != 0 ||
            trace_offset(a, theta, m2, &d2) != 0) return -1;
        if (d1 < d2) lo = m1; else hi = m2;
    }
    return trace_offset(a, theta, (lo + hi) * 0.5f, out);
}

/* closed-form fast path: d_max ~ a (B x + C x^2), x = 1 - cos theta.
   no trig beyond one cosine; error vs exact tracing is under 10% on
   30..85 deg and under 8% on the module's 40..70 deg range. */
static int max_offset_fast(float a, float theta, float* out) {
    if (a <= 0.0f) return -1;
    if (theta <= 0.0f || theta >= M_PI) return -2;
    float x = 1.0f - cosf(theta);
    *out = a * (DROP_FAST_B * x + DROP_FAST_C * x * x);
    return 0;
}

/* paraxial lens magnification at the cap centre, m = n v / |u| with the
   object (the leaf texture) on the contact plane one cap height below. */
static int centre_magnification(float a, float theta, float* out) {
    float R = 0.0f, h = 0.0f, zc = 0.0f;
    if (cap_geometry(a, theta, &R, &h, &zc) != 0) return -1;
    float inv_v = (DROP_N_WATER - 1.0f) / R - DROP_N_WATER / h;
    if (fabsf(inv_v) < 1e-12f) return -2;
    float v = 1.0f / inv_v;
    *out = DROP_N_WATER * v / (-h);
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* energies in mJ/m^2: gamma_lv of water ~ 72, a mildly hydrophilic
       cuticle (gamma_sv > gamma_sl), and rough vs smooth leaf patches. */
    float theta = 0.0f;
    check("angle_ok", contact_angle(80.0f, 55.0f, 72.0f, DROP_WENZEL_R, &theta) == 0);
    float theta_deg = theta * 180.0f / M_PI;
    check("angle_near_40", fabsf(theta_deg - 40.0f) < 2.0f);

    float theta_smooth = 0.0f;
    contact_angle(80.0f, 55.0f, 72.0f, 1.0f, &theta_smooth);
    check("smooth_is_young", fabsf(theta_smooth - acosf(25.0f / 72.0f)) < 1e-5f);
    check("rough_flattens", theta < theta_smooth);

    float theta_bad = 0.0f;
    check("bad_gamma", contact_angle(80.0f, 55.0f, 0.0f, 1.0f, &theta_bad) == -1);
    check("bad_roughness", contact_angle(80.0f, 55.0f, 72.0f, 0.5f, &theta_bad) == -2);

    /* geometry at both ends of the angle range */
    float R = 0.0f, h = 0.0f, zc = 0.0f;
    check("geom_ok", cap_geometry(1.0f, theta, &R, &h, &zc) == 0);
    check("R_grows_flat", R > 1.0f);
    check("h_below_footprint", h > 0.0f && h < 1.0f);
    check("bad_radius", cap_geometry(0.0f, theta, &R, &h, &zc) == -1);
    check("bad_angle", cap_geometry(1.0f, M_PI, &R, &h, &zc) == -2);

    float th40 = 40.0f * M_PI / 180.0f;
    float th70 = 70.0f * M_PI / 180.0f;
    float R40 = 0.0f, h40 = 0.0f, z40 = 0.0f, R70 = 0.0f, h70 = 0.0f, z70 = 0.0f;
    cap_geometry(1.0f, th40, &R40, &h40, &z40);
    cap_geometry(1.0f, th70, &R70, &h70, &z70);
    check("R40_value", fabsf(R40 - 1.55572f) < 2e-3f);
    check("h40_value", fabsf(h40 - 0.36397f) < 2e-3f);
    check("rounder_smaller_R", R70 < R40);
    check("rounder_taller", h70 > h40);

    /* refraction offsets: exact tracing at the two angle endpoints */
    float d = 0.0f;
    check("trace_ok", trace_offset(1.0f, th40, th40 * 0.5f, &d) == 0);
    check("trace_inward", d > 0.0f);
    float d_rim = 1.0f;
    trace_offset(1.0f, th40, th40, &d_rim);
    check("rim_zero", fabsf(d_rim) < 1e-5f);
    check("bad_alpha", trace_offset(1.0f, th40, th40 + 0.1f, &d) == -3);

    float d40 = 0.0f, d70 = 0.0f;
    max_offset(1.0f, th40, &d40);
    max_offset(1.0f, th70, &d70);
    check("d40_value", fabsf(d40 - 0.02510f) < 2e-3f);
    check("d70_value", fabsf(d70 - 0.08985f) < 2e-3f);
    check("offset_grows_with_angle", d70 > d40 * 3.0f);

    /* the fast closed form must stay within 10% of exact tracing */
    float f40 = 0.0f, f70 = 0.0f;
    max_offset_fast(1.0f, th40, &f40);
    max_offset_fast(1.0f, th70, &f70);
    check("fast40_within_10pct", fabsf(f40 - d40) / d40 <= 0.10f);
    check("fast70_within_10pct", fabsf(f70 - d70) / d70 <= 0.10f);
    check("fast_bad_radius", max_offset_fast(-1.0f, th40, &f40) == -1);

    /* scan the whole angle range: monotone offset, fast path under 10% */
    int mono_ok = 1, fast_ok = 1;
    float prev = 0.0f;
    for (int i = 0; i <= 30; i++) {
        float t = (40.0f + i * 1.0f) * M_PI / 180.0f;
        float de = 0.0f, df = 0.0f;
        max_offset(1.0f, t, &de);
        max_offset_fast(1.0f, t, &df);
        if (i > 0 && de <= prev) mono_ok = 0;
        if (fabsf(df - de) / de > 0.10f) fast_ok = 0;
        prev = de;
    }
    check("offset_monotone", mono_ok);
    check("fast_path_10pct_grid", fast_ok);

    /* centre magnification: upright, above one, stronger for rounder drops */
    float m40 = 0.0f, m70 = 0.0f;
    centre_magnification(1.0f, th40, &m40);
    centre_magnification(1.0f, th70, &m70);
    check("mag_upright", m40 > 1.0f && m70 > 1.0f);
    check("mag_grows", m70 > m40);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
