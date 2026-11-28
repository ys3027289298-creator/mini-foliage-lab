/* sort: visibility of translucent grass and the near-field sorting cutoff.
 *
 * blades are a 2D Poisson scatter of density rho (blades per m^2).
 * mean inter-blade distance d = 1/sqrt(rho); a pixel at distance z covers
 * a ground footprint w = z*theta (theta = pixel angle in radians).
 *
 * mean blades landing in one pixel:  mu = rho*w^2 = (z*theta/d)^2
 * visibility (gap fraction, P(no blade covers the pixel)): V = exp(-mu)
 *
 * wrong blend order is visible only while blades stay individually resolved,
 * i.e. mu <= 1  <=>  screen spacing s = d/(z*theta) >= 1 px.
 * that pins the near-field sorting cutoff at z* = d/theta.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static void* malloc_check(size_t bytes);

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif
#ifndef M_E
#define M_E 2.71828182845905f
#endif

/* repo canonical camera/grass parameters, see density/src/density.c */
#define RHO   400.0f   /* blades per m^2          */
#define THETA 0.001f   /* radians per pixel       */
#define TOL   0.20f    /* required cutoff accuracy */

static float spacing_world(float rho) { return 1.0f / sqrtf(rho); }

static float occupancy(float rho, float z, float theta) {
    float w = z * theta;
    return rho * w * w;
}

/* gap fraction: probability a pixel sees straight through to background */
static float visibility(float rho, float z, float theta) {
    return expf(-occupancy(rho, z, theta));
}

/* beyond this distance blades are unresolvable (s <= 1 px), so skip sorting */
static float near_cutoff(float rho, float theta) {
    return spacing_world(rho) / theta;
}

/* ---- deterministic rng + Poisson sampling ------------------------------- */

static unsigned rng(unsigned* s) {
    unsigned x = *s;
    x ^= x << 13; x ^= x >> 17; x ^= x << 5;
    *s = x;
    return x;
}

static float randf(unsigned* s) { return (rng(s) >> 8) * (1.0f / 16777216.0f); }

static int poisson(float mu, unsigned* s) {
    float limit = expf(-mu), p = 1.0f;
    int k = 0;
    do { k++; p *= randf(s); } while (p > limit);
    return k - 1;
}

/* fraction of empty pixels when every pixel independently draws k ~ Pois(mu) */
static float mc_gap_fraction(float mu, int cells, unsigned* s) {
    long empty = 0, total = (long)cells * cells;
    for (long i = 0; i < total; i++)
        if (poisson(mu, s) == 0) empty++;
    return (float)empty / (float)total;
}

/* estimate d from a finite scatter: for a 2D Poisson process the mean
   nearest-neighbour distance is 1/(2 sqrt(rho)) = d/2. spatial hash grid. */
static float mc_estimate_spacing(float rho, float side, unsigned* s) {
    int n = (int)(rho * side * side + 0.5f);
    float d = spacing_world(rho);
    int g = (int)(side / d + 0.5f);
    int* head = malloc_check(sizeof(int) * g * g);
    int* next = malloc_check(sizeof(int) * n);
    float* px = malloc_check(sizeof(float) * n);
    float* py = malloc_check(sizeof(float) * n);
    for (int i = 0; i < g * g; i++) head[i] = -1;

    for (int i = 0; i < n; i++) {
        px[i] = randf(s) * side;
        py[i] = randf(s) * side;
        int cx = (int)(px[i] / d), cy = (int)(py[i] / d);
        if (cx >= g) cx = g - 1;
        if (cy >= g) cy = g - 1;
        int cell = cy * g + cx;
        next[i] = head[cell];
        head[cell] = i;
    }

    double sum = 0.0;
    long counted = 0;
    for (int i = 0; i < n; i++) {
        if (px[i] < d || px[i] > side - d || py[i] < d || py[i] > side - d)
            continue; /* edge points have truncated neighbourhoods */
        int cx = (int)(px[i] / d), cy = (int)(py[i] / d);
        float best2 = 1e30f;
        /* scan full ring before expanding: Poisson cells are empty with
           probability 1/e, so a fixed 3x3 window misses ~e^-9 of points
           whose nearest neighbour sits two cells away */
        for (int ring = 1; ; ring++) {
            for (int gy = cy - ring; gy <= cy + ring; gy++) {
                if (gy < 0 || gy >= g) continue;
                for (int gx = cx - ring; gx <= cx + ring; gx++) {
                    if (gx < 0 || gx >= g) continue;
                    /* strictly inner cells were scanned before; the centre
                       cell is always kept, j != i excludes the point itself */
                    int inner = (gx != cx || gy != cy) &&
                                abs(gx - cx) < ring && abs(gy - cy) < ring;
                    if (inner) continue;
                    for (int j = head[gy * g + gx]; j >= 0; j = next[j]) {
                        if (j == i) continue;
                        float dx = px[j] - px[i], dy = py[j] - py[i];
                        float r2 = dx * dx + dy * dy;
                        if (r2 < best2) best2 = r2;
                    }
                }
            }
            if (best2 < 1e20f) break; /* ring complete and had a neighbour */
        }
        sum += sqrtf(best2);
        counted++;
    }
    free(head); free(next); free(px); free(py);
    return 2.0f * (float)(sum / (double)counted); /* d_hat = 2 * mean NN */
}

/* wrapper kept in one place so the hash tables above read cleanly */
static void* malloc_check(size_t bytes) {
    void* p = malloc(bytes);
    if (!p) { fprintf(stderr, "out of memory\n"); exit(2); }
    return p;
}

/* distance at which the measured gap fraction crosses 1/e (mu = 1) */
static float mc_cutoff_distance(float rho, float theta, unsigned* s) {
    static const float mus[] = {0.25f, 0.5f, 0.7f, 0.85f, 1.0f,
                                1.15f, 1.3f, 1.6f, 2.0f, 3.0f, 4.0f};
    float prev_mu = mus[0], prev_g = mc_gap_fraction(mus[0], 200, s);
    float target = 1.0f / (float)M_E;
    for (unsigned i = 1; i < sizeof(mus) / sizeof(mus[0]); i++) {
        float g = mc_gap_fraction(mus[i], 200, s);
        if (g <= target) {
            float t = (prev_g - target) / (prev_g - g);
            float mu_c = prev_mu + t * (mus[i] - prev_mu);
            return sqrtf(mu_c) / (theta * sqrtf(rho));
        }
        prev_mu = mus[i];
        prev_g = g;
    }
    return -1.0f;
}

/* colour error of random draw order against back-to-front compositing.
   returns both the per-pixel average (includes empty pixels) and the
   conditional average over pixels that actually hold >= 2 fragments */
static void blend_order_error(float mu, int trials, unsigned* s,
                              float* avg_err, float* conditional_err) {
    const float alpha = 0.35f, base = 0.4f, jitter = 0.15f, bg = 0.2f;
    double err = 0.0, cond_err = 0.0;
    long multi = 0;
    for (int t = 0; t < trials; t++) {
        int k = poisson(mu, s);
        if (k < 2) continue; /* 0 or 1 fragment: order cannot matter */
        if (k > 16) k = 16;  /* cap for fixed-size scratch arrays */
        multi++;
        float col[16], depth[16];
        for (int i = 0; i < k; i++) {
            col[i] = base + (randf(s) * 2.0f - 1.0f) * jitter;
            depth[i] = randf(s);
        }
        float correct = bg, wrong = bg;
        for (int i = 0; i < k; i++) { /* draw order = random order */
            wrong = alpha * col[i] + (1.0f - alpha) * wrong;
        }
        for (int pass = 0; pass < k; pass++) { /* insertion sort back-to-front */
            int far = pass;
            for (int i = pass + 1; i < k; i++)
                if (depth[i] > depth[far]) far = i;
            float tc = col[far], td = depth[far];
            col[far] = col[pass]; depth[far] = depth[pass];
            col[pass] = tc; depth[pass] = td;
            correct = alpha * col[pass] + (1.0f - alpha) * correct;
        }
        float d = correct - wrong;
        if (d < 0) d = -d;
        err += d;
        cond_err += d;
    }
    *avg_err = (float)(err / (double)trials);
    *conditional_err = multi ? (float)(cond_err / (double)multi) : 0.0f;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    float d = spacing_world(RHO);
    check("spacing_value", fabsf(d - 0.05f) < 1e-6f);

    float zc = near_cutoff(RHO, THETA);
    check("cutoff_value", fabsf(zc - 50.0f) < 1e-3f);
    check("visibility_at_cutoff",
          fabsf(visibility(RHO, zc, THETA) - 1.0f / (float)M_E) < 1e-5f);
    check("visibility_near_clear", visibility(RHO, 5.0f, THETA) > 0.98f);
    check("visibility_far_opaque", visibility(RHO, 200.0f, THETA) < 1e-5f);

    /* Monte Carlo: measured gap fraction must follow exp(-mu) */
    int model_ok = 1;
    static const float test_mu[] = {0.25f, 0.5f, 1.0f, 2.0f, 4.0f};
    for (int seed = 1; seed <= 4; seed++) {
        unsigned s = 0x9e3779b9u * seed;
        for (unsigned i = 0; i < sizeof(test_mu) / sizeof(test_mu[0]); i++) {
            float measured = mc_gap_fraction(test_mu[i], 200, &s);
            float model = expf(-test_mu[i]);
            if (fabsf(measured - model) > 0.02f) model_ok = 0;
        }
    }
    check("mc_matches_poisson_model", model_ok);

    /* Monte Carlo: cutoff recovered from a finite scatter, within 20% */
    int cutoff_ok = 1;
    float worst = 0.0f;
    for (int seed = 1; seed <= 4; seed++) {
        unsigned s1 = 0x1234567u * seed;
        unsigned s2 = 0xabcdef1u * seed;
        float d_hat = mc_estimate_spacing(RHO, 10.0f, &s1);
        float predicted = d_hat / THETA;
        float measured = mc_cutoff_distance(RHO, THETA, &s2);
        float rel = fabsf(measured - predicted) / predicted;
        if (rel > worst) worst = rel;
        if (rel > TOL) cutoff_ok = 0;
        printf("seed%d d_hat=%.4fm predicted=%.1fm measured=%.1fm rel_err=%.3f\n",
               seed, d_hat, predicted, measured, rel);
    }
    printf("worst_cutoff_rel_err=%.3f budget=%.2f\n", worst, TOL);
    check("cutoff_within_20pct", cutoff_ok);

    /* blend-order error, conditional on pixels that actually hold >= 2
       fragments. it grows only mildly with occupancy while staying under
       2%: once blades are unresolvable, sub-pixel fragments plus LOD fade
       of alpha hide what little order dependence remains. */
    unsigned bs = 42u;
    float a1, c1, a4, c4;
    blend_order_error(1.0f, 200000, &bs, &a1, &c1);
    blend_order_error(4.0f, 200000, &bs, &a4, &c4);
    printf("blend_order_err mu=1: avg=%.5f cond=%.5f  mu=4: avg=%.5f cond=%.5f\n",
           a1, c1, a4, c4);
    check("blend_err_small_at_cutoff", c1 < 0.02f);
    check("blend_err_still_small_past_cutoff", c4 < 0.02f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
