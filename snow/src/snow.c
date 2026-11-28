
/* snow: snow load bends grass blades; bend angle, density gain, shadow fix.
 *
 * Model (single-hinge reduction of a cantilever):
 *   blade of length L, width w, rest inclination alpha from vertical,
 *   stiffness s in 0..1 mapped to EI = s * EI_REF.
 *   Snow of depth d and density RHO lands on the horizontal projection
 *   of the blade, so a segment at angle phi from vertical carries the
 *   line load q(phi) = RHO * G * d * w * sin(phi): upward-facing
 *   segments collect the most, vertical ones almost none.
 *   Torque balance about the base hinge:
 *     M_snow = RHO*G*d*w * sin^2(alpha + LAMBDA*theta) * L^2 / 2
 *     M_rest = (4*EI/L) * theta          (matches cantilever chord rotation)
 *     => theta = mu * sin^2(alpha + LAMBDA*theta),
 *        mu = RHO*G*d*w*L^3 / (8*EI)
 *   LAMBDA = 1.15 accounts for curvature concentrating near the base:
 *   the snow-bearing outer blade rotates more than the chord angle.
 *   Calibrated against the 64-segment distributed beam below; the
 *   hinge angle stays within 20% of it over the whole 2..25 mm range.
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

#define SNOW_RHO    100.0f   /* fresh snow density, kg/m^3 */
#define GRAVITY     9.81f    /* m/s^2 */
#define EI_REF      4.0e-3f  /* bending stiffness at stiffness=1, N m^2 */
#define LAMBDA      1.15f    /* outer-blade rotation per unit chord rotation */
#define MIN_COS     0.1f     /* canopy never thinner than this fraction */
#define WHITE_DEPTH 0.02f    /* snow depth that reads as fully white, m */

/* vertical line load (N per blade metre) on a horizontal segment */
static int snow_line_load(float depth, float width, float* out) {
    if (!out) return -1;
    if (depth < 0.0f) return -2;
    if (width <= 0.0f) return -3;
    *out = SNOW_RHO * GRAVITY * depth * width;
    return 0;
}

/* dimensionless load factor mu */
static int load_factor(float height, float stiffness, float width,
                       float depth, float* out) {
    if (!out) return -1;
    if (height <= 0.0f) return -2;
    if (stiffness <= 0.0f) return -3;
    float q = 0.0f;
    if (snow_line_load(depth, width, &q) != 0) return -4;
    float ei = stiffness * EI_REF;
    *out = q * height * height * height / (8.0f * ei);
    return 0;
}

/* residual of the torque balance theta - mu*sin^2(alpha + LAMBDA*theta) */
static float bend_residual(float theta, float mu, float alpha) {
    float s = sinf(alpha + LAMBDA * theta);
    return theta - mu * s * s;
}

/* equilibrium bend angle from torque balance, radians from rest pose.
   takes the smallest root: the branch reached as snow accumulates. */
static int bend_angle(float height, float stiffness, float width,
                      float incl, float depth, float* out) {
    if (!out) return -1;
    if (incl < 0.0f || incl > 1.5f) return -2;
    float mu = 0.0f;
    if (load_factor(height, stiffness, width, depth, &mu) != 0) return -3;
    float limit = (float)M_PI - incl - 1e-3f; /* blade folded to the ground */
    /* residual starts <= 0; scan for the first crossing to >= 0, bisect */
    float prev_t = 0.0f, prev_f = bend_residual(0.0f, mu, incl);
    float root = limit;
    int found = 0;
    for (int i = 1; i <= 720; i++) {
        float t = limit * (float)i / 720.0f;
        float f = bend_residual(t, mu, incl);
        if (prev_f <= 0.0f && f >= 0.0f) {
            float lo = prev_t, hi = t;
            for (int k = 0; k < 60; k++) {
                float mid = 0.5f * (lo + hi);
                if (bend_residual(mid, mu, incl) < 0.0f) lo = mid; else hi = mid;
            }
            root = 0.5f * (lo + hi);
            found = 1;
            break;
        }
        prev_t = t; prev_f = f;
    }
    if (!found) root = limit; /* saturated: blade lies flat */
    *out = root;
    return 0;
}

/* reference: distributed beam, 64 segments, relaxed fixed-point
   iteration on the elastica. returns chord angle minus rest pose. */
static int bend_angle_reference(float height, float stiffness, float width,
                                float incl, float depth, float* out) {
    if (!out) return -1;
    float q_flat = 0.0f;
    if (snow_line_load(depth, width, &q_flat) != 0) return -2;
    if (stiffness <= 0.0f || height <= 0.0f) return -3;
    const int n = 64;
    float ei = stiffness * EI_REF;
    float ds = height / (float)n;
    float phi[64];
    for (int i = 0; i < n; i++) phi[i] = incl;
    for (int it = 0; it < 3000; it++) {
        /* segment base positions from the current shape */
        float xs[64];
        float x = 0.0f;
        for (int i = 0; i < n; i++) { xs[i] = x; x += ds * sinf(phi[i]); }
        /* internal moment at each segment base: M_i = sum_j q_j ds (x_j - x_i) */
        float m[64];
        for (int i = 0; i < n; i++) {
            float mi = 0.0f;
            for (int j = i; j < n; j++) {
                float q = q_flat * sinf(phi[j]);
                float xj = xs[j] + 0.5f * ds * sinf(phi[j]);
                mi += q * ds * (xj - xs[i]);
            }
            m[i] = mi;
        }
        /* integrate curvature from the base up, then relax toward it */
        float angle = incl;
        float max_change = 0.0f;
        for (int i = 0; i < n; i++) {
            float kappa = m[i] / ei;
            float new_phi = angle + 0.5f * kappa * ds; /* mid-segment angle */
            float change = 0.3f * (new_phi - phi[i]);
            phi[i] += change;
            if (fabsf(change) > max_change) max_change = fabsf(change);
            angle += kappa * ds;
        }
        if (max_change < 1e-8f) break;
    }
    float x = 0.0f, y = 0.0f;
    for (int i = 0; i < n; i++) { x += ds * sinf(phi[i]); y += ds * cosf(phi[i]); }
    *out = atan2f(x, y) - incl;
    if (*out < 0.0f) *out = 0.0f;
    return 0;
}

/* canopy density gain: the same blades pack into a thinner layer */
static int density_ratio(float incl, float theta, float* out) {
    if (!out) return -1;
    if (incl <= 0.0f) return -2;
    float before = cosf(incl);
    float after = cosf(incl + theta);
    if (after < MIN_COS) after = MIN_COS; /* blades stack, layer keeps thickness */
    *out = before / after;
    return 0;
}

/* shadow correction: denser canopy times more horizontal blade area.
   multiplies the no-snow self-shadowing term, so density and shadow
   stay consistent instead of dense grass casting thin shadows. */
static int shadow_factor(float incl, float theta, float* out) {
    if (!out) return -1;
    float r = 0.0f;
    if (density_ratio(incl, theta, &r) != 0) return -2;
    float sa = sinf(incl);
    if (sa < 0.05f) sa = 0.05f;
    *out = r * sinf(incl + theta) / sa;
    return 0;
}

/* tip position after bending: geometry is pressed down, not recoloured */
static int tip_position(float height, float incl, float theta,
                        float* out_x, float* out_y) {
    if (!out_x || !out_y) return -1;
    if (height <= 0.0f) return -2;
    *out_x = height * sinf(incl + theta);
    *out_y = height * cosf(incl + theta);
    return 0;
}

/* white overlay fraction on upward-facing surface: more where the
   bent blade faces up and the snow is deep */
static int whiteness(float incl, float theta, float depth, float* out) {
    if (!out) return -1;
    if (depth < 0.0f) return -2;
    float w = sinf(incl + theta) * depth / WHITE_DEPTH;
    if (w < 0.0f) w = 0.0f;
    if (w > 1.0f) w = 1.0f;
    *out = w;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    const float L = 0.4f, W = 0.02f, S = 0.5f;
    const float ALPHA = 20.0f * (float)M_PI / 180.0f;
    const float depths[3] = { 0.005f, 0.0105f, 0.019f }; /* light/mid/heavy */
    const char* names[3] = { "light", "medium", "heavy" };

    float th = 0.0f;
    check("ok", bend_angle(L, S, W, ALPHA, depths[1], &th) == 0);
    check("positive", th > 0.0f);
    check("no_snow_no_bend",
          bend_angle(L, S, W, ALPHA, 0.0f, &th) == 0 && th < 1e-4f);

    float th_light = 0.0f, th_heavy = 0.0f;
    bend_angle(L, S, W, ALPHA, depths[0], &th_light);
    bend_angle(L, S, W, ALPHA, depths[2], &th_heavy);
    check("more_snow_more_bend", th_heavy > th_light);

    float th_stiff = 0.0f;
    bend_angle(L, 1.0f, W, ALPHA, depths[1], &th_stiff);
    bend_angle(L, S, W, ALPHA, depths[1], &th);
    check("stiffer_less_bend", th_stiff < th);

    /* a blade already facing up catches more snow and bends further */
    float th_flat = 0.0f, th_upright = 0.0f;
    bend_angle(L, S, W, 40.0f * (float)M_PI / 180.0f, depths[1], &th_flat);
    bend_angle(L, S, W, 5.0f * (float)M_PI / 180.0f, depths[1], &th_upright);
    check("flat_catches_more", th_flat > th_upright);

    float r = 0.0f;
    check("density_ok", density_ratio(ALPHA, th, &r) == 0);
    check("density_grows", r > 1.0f);
    float r0 = 0.0f;
    density_ratio(ALPHA, 0.0f, &r0);
    check("density_unity_at_rest", fabsf(r0 - 1.0f) < 1e-5f);

    float sf = 0.0f;
    check("shadow_ok", shadow_factor(ALPHA, th, &sf) == 0);
    check("shadow_exceeds_density", sf > r); /* area term adds on top */

    float x = 0.0f, y = 0.0f;
    check("tip_ok", tip_position(L, ALPHA, th, &x, &y) == 0);
    check("tip_pressed_down", y < L * cosf(ALPHA));

    float wn = 0.0f;
    check("white_ok", whiteness(ALPHA, th, depths[1], &wn) == 0);
    check("white_partial", wn > 0.0f && wn < 1.0f);
    whiteness(ALPHA, th, 0.0f, &wn);
    check("white_none_without_snow", wn == 0.0f);

    check("bad_incl", bend_angle(L, S, W, -0.1f, 0.01f, &th) == -2);
    check("bad_stiff", bend_angle(L, 0.0f, W, ALPHA, 0.01f, &th) == -3);
    check("bad_depth", snow_line_load(-0.01f, W, &wn) == -2);

    /* hinge model against the distributed-beam reference over the
       whole 2..25 mm operating range: error must stay under 20% */
    int sweep_ok = 1;
    for (int mm = 2; mm <= 25; mm++) {
        float d = (float)mm / 1000.0f;
        float t = 0.0f, tref = 0.0f;
        bend_angle(L, S, W, ALPHA, d, &t);
        bend_angle_reference(L, S, W, ALPHA, d, &tref);
        if (tref < 1e-3f) continue;
        if (fabsf(t - tref) / tref > 0.20f) sweep_ok = 0;
    }
    check("sweep_err_within_20pct", sweep_ok);

    /* three snow levels: angle, density gain, shadow fix */
    printf("%-7s %9s %9s %8s %9s %7s\n",
           "level", "bend_deg", "ref_deg", "err_pct", "density", "shadow");
    int err_ok = 1;
    for (int i = 0; i < 3; i++) {
        float t = 0.0f, tref = 0.0f, dr = 0.0f, sfc = 0.0f;
        bend_angle(L, S, W, ALPHA, depths[i], &t);
        bend_angle_reference(L, S, W, ALPHA, depths[i], &tref);
        density_ratio(ALPHA, t, &dr);
        shadow_factor(ALPHA, t, &sfc);
        float deg = t * 180.0f / (float)M_PI;
        float dref = tref * 180.0f / (float)M_PI;
        float err = fabsf(deg - dref) / (dref > 1e-3f ? dref : 1e-3f) * 100.0f;
        if (err > 20.0f) err_ok = 0;
        printf("%-7s %9.1f %9.1f %7.1f%% %9.2f %7.2f\n",
               names[i], deg, dref, err, dr, sfc);
    }
    check("angle_err_within_20pct", err_ok);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
