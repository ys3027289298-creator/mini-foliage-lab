
/* cull: two-stage grass culling (frustum, then double-sided back-face),
   retention fractions from the normal distribution, and the optimal
   culling granularity (blades per tuft) maximising net time saved. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif
#ifndef M_E
#define M_E 2.71828182845905f
#endif

/* ---- part 1: retention fraction ---------------------------------------- */

/* single-sided blades: a blade is kept when n.v > 0, theta < pi/2.
   for isotropic normals p(theta) = 1/2 sin theta over the hemisphere,
   R1 = integral_0^{pi/2} p dtheta = 1/2. */
static float retain_single_iso(void) {
    return 0.5f;
}

/* double-sided blades use |n.v|, so no blade fails the sign test at all:
   with a grazing cutoff tau (|n.v| >= tau kept) the isotropic fraction is
   R2(tau) = P(|cos theta| >= tau) = 1 - tau. tau = 0 means pure back-face
   culling, which removes nothing: that is the price of two-sided blades. */
static float retain_double_iso(float tau) {
    if (tau < 0.0f) tau = 0.0f;
    if (tau > 1.0f) tau = 1.0f;
    return 1.0f - tau;
}

/* general distribution: integrate an arbitrary normal pdf p(theta) over
   the kept angular range. range_half: single-sided -> pi/2; double-sided
   with cutoff tau -> arccos(tau), and both theta and pi-theta are kept. */
static float integrate_pdf(float (*pdf)(float), float theta_max, int both_poles) {
    enum { STEPS = 10000 };
    float sum = 0.0f, h = theta_max / STEPS;
    for (int i = 0; i < STEPS; i++) {
        float theta = (i + 0.5f) * h;
        sum += pdf(theta) * h;
        if (both_poles) sum += pdf((float)M_PI - theta) * h;
    }
    return sum;
}

static float iso_pdf(float theta) { return 0.5f * sinf(theta); }

/* ---- part 2: granularity cost model ------------------------------------- */
/*
   M candidate blades after the previous stage; each blade independently
   survives with probability s. Culling in tufts of g blades: a tuft is
   drawn unless all g blades cull.
     survivors K(g) = M (1 - (1-s)^g)
     cull tests     = M/g, cull cost C(g) = c M/g
     total frame    = c M/g + d K(g)
   benefit over no cull per candidate: B(g) = (1-s)^g - alpha/g, alpha=c/d.
*/

static float tuft_survivors(float M, float s, float g) {
    return M * (1.0f - powf(1.0f - s, g));
}

static float cull_cost(float M, float g, float c) {
    return c * M / g;
}

/* principal branch W_0 of Lambert W via Newton iteration */
static float lambert_w0(float x) {
    float w = x / (1.0f + x);
    for (int i = 0; i < 100; i++) {
        float ew = expf(w);
        float step = (w * ew - x) / (ew * (w + 1.0f));
        w -= step;
        if (fabsf(step) < 1e-10f) break;
    }
    return w;
}

/* optimal continuous granularity; returns -1 when no granularity beats the
   no-cull baseline.
   stationary point of B: alpha/g^2 = -ln(1-s) (1-s)^g
   => g* = -(2/L) W_0(-(L/2) sqrt(alpha/L)), L = -ln(1-s)
   global answer is the better of boundary g=1 and this interior point. */
static float optimal_granularity(float s, float alpha) {
    if (!(s > 0.0f && s < 1.0f) || alpha <= 0.0f) return -1.0f;
    float L = -logf(1.0f - s);
    float best_g = 1.0f;
    float best_b = (1.0f - s) - alpha;      /* B at the boundary */
    float arg = -(L / 2.0f) * sqrtf(alpha / L);
    if (arg >= -1.0f / (float)M_E) {         /* W_0 has a real value */
        float g_int = -(2.0f / L) * lambert_w0(arg);
        if (g_int >= 1.0f) {
            float b_int = powf(1.0f - s, g_int) - alpha / g_int;
            if (b_int > best_b) { best_g = g_int; best_b = b_int; }
        }
    }
    return best_b > 0.0f ? best_g : -1.0f;
}

/* ---- self test ---------------------------------------------------------- */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}
static int nearf(float a, float b, float rel) {
    return fabsf(a - b) <= rel * fabsf(b);
}

int main(void) {
    /* part 1: retention, tolerances inside the 20% budget (use 5% here) */
    check("single_iso_half", nearf(retain_single_iso(), 0.5f, 0.05f));
    check("double_no_cutoff_all", nearf(retain_double_iso(0.0f), 1.0f, 0.05f));
    check("double_tau10_retains90", nearf(retain_double_iso(0.1f), 0.9f, 0.05f));
    check("double_tau20_retains80", nearf(retain_double_iso(0.2f), 0.8f, 0.05f));

    /* general pdf integration reproduces the isotropic closed forms */
    float r1 = integrate_pdf(iso_pdf, (float)M_PI / 2.0f, 0);
    float r2 = integrate_pdf(iso_pdf, acosf(0.1f), 1);
    check("pdf_single_matches", nearf(r1, 0.5f, 0.02f));
    check("pdf_double_matches", nearf(r2, 0.9f, 0.02f));

    /* part 2: fine (g=1) vs coarse (g=8) on a lab patch.
       40000 blades, 1/3 inside the frustum -> M=13333, c=4 ns, d=100 ns. */
    float M = 40000.0f / 3.0f, c = 4e-9f, d = 1e-7f;
    float s_frust = 1.0f / 3.0f;
    float fine_cost = cull_cost(M, 1.0f, c);
    float coarse_cost = cull_cost(M, 8.0f, c);
    check("fine_cull_53us", nearf(fine_cost * 1e6f, 53.3f, 0.05f));
    check("coarse_cull_7us", nearf(coarse_cost * 1e6f, 6.67f, 0.05f));
    check("fine_leaves_third", nearf(tuft_survivors(M, s_frust, 1.0f), M / 3.0f, 0.01f));
    /* independent blades: P(a tuft of 8 has a survivor) = 1 - (2/3)^8 = 0.961 */
    check("coarse_leaves_96pct",
          nearf(tuft_survivors(M, s_frust, 8.0f) / M, 0.961f, 0.02f));

    /* optimal granularity: closed form vs a fine brute-force sweep */
    float alpha = c / d;
    check("realistic_alpha_picks_per_blade", optimal_granularity(s_frust, alpha) == 1.0f);
    /* s=0.9: B(1) = 0.1 - 0.04 = 0.06 > 0, still a small gain at g=1... */
    check("backface_tau10_small_gain", optimal_granularity(0.9f, alpha) == 1.0f);
    /* ...but with no grazing cutoff (s=1) nothing can be culled: no payback */
    check("backface_no_cutoff_skip", optimal_granularity(0.9999f, alpha) < 0.0f);

    static const struct { float s; float a; float expect; } cases[] = {
        { 0.10f, 0.30f, 1.86f },
        { 0.10f, 0.50f, 2.48f },
        { 0.33f, 0.50f, 1.51f },
        { 0.33f, 0.80f, 2.19f },
        { 0.50f, 0.50f, 1.36f },
    };
    int optimum_ok = 1;
    for (unsigned i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        float gstar = optimal_granularity(cases[i].s, cases[i].a);
        /* brute force over the same continuous grid, same B(g) */
        float best = 1.0f, best_b = -1e30f;
        for (int k = 0; k <= 200000; k++) {
            float g = 1.0f + 4095.0f * k / 200000.0f;
            float b = powf(1.0f - cases[i].s, g) - cases[i].a / g;
            if (b > best_b) { best_b = b; best = g; }
        }
        if (!nearf(gstar, best, 0.20f) || !nearf(gstar, cases[i].expect, 0.20f))
            optimum_ok = 0;
    }
    check("optimum_within_20pct", optimum_ok);

    /* stationary identity alpha/g^2 = L(1-s)^g at the interior optimum */
    float s = 1.0f / 3.0f, a = 0.5f, g = optimal_granularity(s, a);
    float L = -logf(1.0f - s);
    check("stationary_identity",
          nearf(a / (g * g), L * powf(1.0f - s, g), 0.02f));

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
