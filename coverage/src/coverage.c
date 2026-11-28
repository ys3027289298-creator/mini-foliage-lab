
/* coverage: pixel coverage of the three grass representations (cross quads,
   modelled blade, alpha-cutout billboard) and the coverage-difference
   criterion used to choose between them.

   Everything here is a fraction of the *pixel footprint* at the blade's
   depth, so 1.0 == fully covered == the representation has saturated. */
#include <stdio.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979
#endif

/* The quantization level is one 11-bit step, q = 1/2048.  The switch
   threshold is below it, tau = q/8, so that a switch plus its estimate
   error still fits under a single level.  Tau is what the criterion uses;
   q is the unit the README compares against. */
#define PIXELS_PER_LEVEL 2048
#define LEVEL (1.0f / (float)PIXELS_PER_LEVEL)
#define TAU (LEVEL / 8.0f)

typedef enum { REP_QUAD, REP_CROSS, REP_BILLBOARD } Rep;

typedef struct {
    float len, width;        /* true blade: length L, silhouette width w (m) */
    float cross_w;           /* authored cross width (m); calibrated per asset */
    float bill_len, bill_wid;/* billboard rectangle (m) */
    float bill_alpha;        /* mean alpha of the cutout, 0..1 */
} Geom;

typedef struct {
    float px_per_m;          /* f / d, focal length in px over distance */
    float cos_elev;          /* |cos| of camera elevation over the blade base */
} View;

/* length only stops contributing once its projection drops under a pixel */
static float len_term(const Geom* g, const View* v) {
    float t = g->len * v->px_per_m;
    return t < 1.0f ? t : 1.0f;
}

/* the two shape factors, as a fraction of the representation's own width and
   length.  psi is the angle between the blade plane and the view azimuth, so
   psi = 0 is face-on.  g_Q is 0..1, g_X is 1..sqrt(2); both are weighted by
   the projected length (which saturates at 1) and by cos_elev. */
static float g_quad(float psi, const View* v) {
    return v->cos_elev * (float)fabs(cos((double)psi));
}
static float g_cross(float psi, const View* v) {
    /* two orthogonal planes seen from psi; the shadows add, they do not
       collapse.  This is the far-field (bands thinner than a pixel) form;
       near field the two bands overlap and the union is smaller. */
    return v->cos_elev * (float)(fabs(sin((double)psi)) + fabs(cos((double)psi)));
}

static float clamp1(float t) { return t > 1.0f ? 1.0f : (t < 0.0f ? 0.0f : t); }

/* Angular half-width of the band that a turn of the blade leaves unmatched.
   w_px is the projected width the outline retains at psi = 0 (w for a quad,
   w_x for a cross, 0 for a billboard); q is how many tau the outline has to
   keep to count as present.  On one side of psi the difference sits at its
   maximum w_x*px; on the other, the rep that is turning drops under tau. */
static float band(float w_px, const View* v, float q) {
    float a = w_px * v->cos_elev;
    if (a <= 0.0f) return (float)(M_PI / 2.0);
    float r = TAU * q / a;
    if (r >= 1.0f) return (float)(M_PI / 2.0);
    return (float)asin(r);
}

/* Coverage of one representation: the fraction of the blade's pixel footprint
   that its silhouette fills at depth d.

   C_Q = clamp( S(L) * cos_e * |cos psi|             * w   * px_per_m )
   C_X = clamp( S(L) * cos_e * (|sin psi| + |cos psi|) * w_x * px_per_m )
   C_B =        mean_alpha * L_b * w_b * px_per_m^2

   S(L) = min(1, L*px_per_m) is the length that still fits in a pixel; it
   leaves the quad and the cross identical at distance and is why the two
   converge.  The billboard has no psi because it faces the camera; its
   outline is the alpha edge and the area form makes it mip-stable. */
static float coverage(Rep r, const Geom* g, const View* v, float psi) {
    float lt = len_term(g, v);
    switch (r) {
    case REP_QUAD:
        return clamp1(lt * g_quad(psi, v) * g->width * v->px_per_m);
    case REP_CROSS:
        return clamp1(lt * g_cross(psi, v) * g->cross_w * v->px_per_m);
    case REP_BILLBOARD:
        return clamp1(g->bill_alpha * g->bill_len * g->bill_wid
                      * v->px_per_m * v->px_per_m);
    }
    return 0.0f;
}

/* worst case over the orientation distribution.  No sampling needed, and it
   bounds the difference for every psi; the cost is that both sides must sit
   under tau *and* their per-orientation max must too, which only happens in
   the far field. */
static float coverage_bound(Rep r, const Geom* g, const View* v) {
    switch (r) {
    case REP_QUAD:
        return coverage(REP_QUAD, g, v, 0.0f);
    case REP_CROSS:
        /* max |sin| + |cos| = sqrt(2) at psi = 45 deg */
        return clamp1(len_term(g, v) * 1.41421356f * v->cos_elev
                      * g->cross_w * v->px_per_m);
    case REP_BILLBOARD:
        return coverage(REP_BILLBOARD, g, v, 0.0f);
    }
    return 0.0f;
}

/* cross width that makes the cross mean coverage equal a quad of width w.
   Two shape means are 2/pi and 4/pi, so the disjoint far-field answer is
   w/2; near the camera the two quads of a cross overlap and the union is
   smaller.  union_eta = E[union]/E[sum] is 0.671 for L/w = 19 over the full
   view sphere and 0.707 for upright blades seen horizontally, so the cross
   has to be authored at w / (2 * 0.671) = 0.745 w to match the quad's mean.
   Widths go in, coverage comes out; this is the one authored constant. */
static float cross_width_for_parity(float width, float union_eta) {
    if (union_eta <= 0.0f) return 0.0f;
    return 0.5f * width / union_eta;
}

/* ---- orientation estimate ------------------------------------------- */

typedef struct { float q, x, diff; } Est;

/* psi[] is the patch's actual blade azimuths; no histogram, no per-sample
   trig tables -- just project each instance's orientation once. */
static int estimate_diff(const Geom* g, const View* v, const float* psi, int n, Est* out) {
    if (!g || !v || !psi || !out || n < 2) return -1;
    double sq = 0.0, sx = 0.0;
    for (int i = 0; i < n; i++) {
        sq += coverage(REP_QUAD, g, v, psi[i]);
        sx += coverage(REP_CROSS, g, v, psi[i]);
    }
    out->q = (float)(sq / n);
    out->x = (float)(sx / n);
    out->diff = out->x - out->q;
    return 0;
}

/* sd of the per-blade difference for uniform azimuths, on the shape factors
   alone (no width, no clamp, so no geometry in it): g_X - g_Q has mean 0.264
   and sd 0.321.  Evaluating both reps on the same blade is what buys this;
   sampling them separately would give sqrt(0.125^2 + 0.308^2) = 0.333.
   The width and the clamp only scale it down. */
#define SIGMA_DIFF 0.321f

/* half-width of the 95% error bar on the estimated difference.  This is the
   error of the mean in coverage units, so it does not shrink with distance
   (the clamp lowers sigma somewhat but not enough to matter). */
static float sample_error(int n) {
    if (n < 1) return 0.0f;
    return 2.0f * SIGMA_DIFF / sqrtf((float)n);
}

/* samples needed for a given absolute error on the difference */
static int n_for_error(float eps) {
    if (eps <= 0.0f) return -1;
    double n = 4.0 * (double)SIGMA_DIFF * SIGMA_DIFF / ((double)eps * eps);
    if (n > 2.0e9) return -2;
    return (int)ceil(n);
}

/* deterministic sufficient condition: both representations are below one
   tau for every orientation, so the switch cannot move more than tau.
   For a thin blade this needs w*px_per_m < tau, i.e. 138 km, where the
   blade is 1.1e-3 px long.  Safe, and useless in the range anyone draws. */
static int may_switch_bound(const Geom* g, const View* v, float tau) {
    float bq = coverage_bound(REP_QUAD, g, v);
    float bx = coverage_bound(REP_CROSS, g, v);
    return (bq > bx ? bq : bx) <= tau;
}

/* ---- billboard alpha ------------------------------------------------- */

/* texels needed so the mean alpha of the cutout is known to +-tau/2.
   At tau = q/8 this is 2.7e8, a 16302-px square, so it is not obtainable
   by counting texels: take the coverage the cutout was authored at.  At one
   level q it would be 4.15e6, which is a normal 2048^2 sheet and worth
   computing once at import. */
static double billboard_texels_needed(float alpha, float tau) {
    if (tau <= 0.0f) return -1.0;
    double a = alpha;
    return 4.0 * a * (1.0 - a) / ((double)tau * tau);
}

/* sRGB round trip; the mean alpha filter has to run in linear light */
static double srgb_to_linear(double c) {
    return c <= 0.04045 ? c / 12.92 : pow((c + 0.055) / 1.055, 2.4);
}
static double linear_to_srgb(double c) {
    return c <= 0.0031308 ? 12.92 * c : 1.055 * pow(c, 1.0 / 2.4) - 0.055;
}
/* a box filter that averages alpha in encoded space overshoots by this much */
static float mip_alpha_bias(float alpha) {
    return 0.5f * (0.5f - alpha);
}

/* worst 8-bit sRGB step in linear light, at white */
static float srgb_worst_quantum(void) {
    return (float)(1.0 - srgb_to_linear(254.0 / 255.0));
}

/* the dominance argument for stratifying by orientation.  Normalise the
   per-blade difference to f = |d| / d_max; a stratified estimator returns
   per-stratum local means, so its residual is bounded by d_max times the
   within-stratum spread of f, which at K frames per stratum is
   sqrt(Var[f] / K).  The point of normalising is that d_max is the largest
   mismatch anywhere and it *shrinks with distance* -- that is what would
   make tau reachable.
   The catch is that Var[f] is 0.10 for this shape: f is near 1 in the
   half-plane where the quad is edge-on and near 0 in the other, and the
   quad saturates through the first, so a stratum has to span a whole
   half-plane before it is homogeneous. */
typedef struct { float dmax, kappa, bound; } Dom;

static int dominance_bound(const Geom* g, const View* v, int per_stratum, Dom* out) {
    if (!out || per_stratum < 1) return -1;
    float dmax = 0.0f;
    const int n = 65536;
    for (int i = 0; i < n; i++) {
        float psi = (float)(2.0 * M_PI * (i + 0.5) / n);
        float d = fabsf(coverage(REP_CROSS, g, v, psi)
                      - coverage(REP_QUAD, g, v, psi));
        if (d > dmax) dmax = d;
    }
    if (dmax <= 0.0f) { out->dmax = out->kappa = out->bound = 0.0f; return 0; }
    out->dmax = dmax;
    double m = 0.0, m2 = 0.0;
    for (int i = 0; i < n; i++) {
        float psi = (float)(2.0 * M_PI * (i + 0.5) / n);
        double f = fabsf(coverage(REP_CROSS, g, v, psi)
                       - coverage(REP_QUAD, g, v, psi)) / dmax;
        m += f; m2 += f * f;
    }
    m /= n; m2 /= n;
    out->kappa = (float)(m2 - m * m);
    out->bound = dmax * sqrtf(out->kappa / (float)per_stratum);
    return 0;
}

/* samples n such that the estimator can pin the switch to tau.  This is the
   number to quote: with the sd fixed by the orientation distribution, the
   error bar 2*sd/sqrt(n) has to fall under tau.  The per-blade sd does not
   fall with distance for this difference, so n is the same at every depth. */
static int samples_for_tau(void) { return n_for_error(TAU); }

/* ---- tests ----------------------------------------------------------- */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    Geom g = { 0.150f, 0.008f, 0.005961f, 0.020f, 0.010f, 0.55f };
    View near_v = { 1000.0f, 1.0f };   /* 150 mm blade at 1 m */
    View mid_v  = { 60.0f, 1.0f };    /* nothing saturated */
    View far_v  = { 0.05f, 1.0f };    /* 20 km: both reps sub-quantum at every psi */
    float p = 0.0f;

    /* 1. quad: face-on saturates, edge-on vanishes */
    check("quad_face", fabsf(coverage(REP_QUAD, &g, &near_v, 0.0f) - 1.0f) < 1e-6f);
    check("quad_edge_zero",
          coverage(REP_QUAD, &g, &near_v, 1.5707963f) < 1e-6f);

    /* 2. cross never collapses: its minimum over psi is 1/sqrt2 of its max */
    float minx = 1e9f, maxx = 0.0f;
    for (int i = 0; i < 720; i++) {
        float psi = i * 3.14159265f / 360.0f;
        float c = coverage(REP_CROSS, &g, &mid_v, psi);
        if (c < minx) minx = c;
        if (c > maxx) maxx = c;
    }
    check("cross_no_collapse", minx > 0.0f && fabsf(maxx / minx - 1.41421356f) < 1e-3f);
    /* and it is wider than the quad exactly where the quad is thin */
    check("cross_wider_than_quad_edge_on",
          coverage(REP_CROSS, &g, &near_v, 1.5707963f)
        > coverage(REP_QUAD, &g, &near_v, 1.5707963f));

    /* 3. billboard is orientation free and mip-filtered alpha driven */
    check("billboard_psi_free",
          coverage(REP_BILLBOARD, &g, &near_v, 0.3f)
        == coverage(REP_BILLBOARD, &g, &near_v, 2.1f));
    check("billboard_alpha_linear",
          fabsf(coverage(REP_BILLBOARD, &g, &mid_v, 0.0f) / g.bill_alpha - 0.72f) < 1e-4f);

    /* 4. the bound dominates every orientation */
    int dominates = 1;
    for (int i = 0; i < 720; i++) {
        float psi = i * 3.14159265f / 360.0f;
        if (coverage(REP_QUAD, &g, &far_v, psi) > coverage_bound(REP_QUAD, &g, &far_v) + 1e-6f)
            dominates = 0;
        if (coverage(REP_CROSS, &g, &far_v, psi) > coverage_bound(REP_CROSS, &g, &far_v) + 1e-6f)
            dominates = 0;
    }
    check("bound_dominates", dominates);

    /* 5. bound route: when both are sub-quantum for every orientation,
          |diff| <= tau everywhere.  It is a far-field test: for a thin blade
          the quad's bound is w*px_per_m, so it needs px_per_m < tau/w =
          7.6e-3, i.e. 138 km.  The blade is 1.1e-3 px long there. */
    check("bound_sub_quantum", may_switch_bound(&g, &far_v, TAU) == 1);
    int diff_ok = 1;
    for (int i = 0; i < 720; i++) {
        float psi = i * 3.14159265f / 360.0f;
        float d = coverage(REP_CROSS, &g, &far_v, psi)
                - coverage(REP_QUAD, &g, &far_v, psi);
        if (fabsf(d) > TAU) diff_ok = 0;
    }
    check("bound_implies_diff", diff_ok);
    /* the cross's 45-degree bound is the binding one (sqrt2 x the quad) */
    check("bound_is_cross", coverage_bound(REP_CROSS, &g, &far_v)
                          > coverage_bound(REP_QUAD, &g, &far_v));
    /* and it refuses near field, where the quad saturates */
    check("bound_rejects_near", may_switch_bound(&g, &near_v, TAU) == 0);

    /* 6. cross width for parity: disjoint field needs exactly w/2 */
    check("parity_disjoint", fabsf(cross_width_for_parity(0.008f, 1.0f) - 0.004f) < 1e-7f);
    check("parity_union", fabsf(cross_width_for_parity(0.008f, 0.671f) - 0.005961f) < 1e-5f);

    /* 7. mean parity over the azimuth distribution (disjoint model).
          E[g_Q] = 2/pi, E[g_X] = 4/pi, so w_x = w/2 matches the means. */
    {
        View v = { 100.0f, 1.0f };    /* thin-ribbon form, nothing saturated */
        Geom gc = g;
        gc.cross_w = cross_width_for_parity(g.width, 1.0f);
        double mq = 0.0, mx = 0.0;
        int n = 200000;
        for (int i = 0; i < n; i++) {
            float psi = (float)(2.0 * M_PI * (i + 0.5) / n);
            mq += coverage(REP_QUAD, &gc, &v, psi);
            mx += coverage(REP_CROSS, &gc, &v, psi);
        }
        mq /= n; mx /= n;
        check("mean_parity", fabs(mx - mq) < 0.002 * mq && mq > 0.0005);
        p = (float)mq;
    }

    /* 7b. the band where the switch can move one tau (q=1).  At 8 m, where
          the width first resolves into a whole pixel, psi < 0.0035 deg; at
          20 m it is 0.0087 deg; at 138 km, where the outline first fits
          under tau at every yaw, it opens to the whole hemisphere.  Note
          how far the band is from anywhere a blade is drawn. */
    {
        View d8  = { 125.0f, 1.0f };      /* 8 m */
        View d15 = { 66.6667f, 1.0f };   /* 15 m */
        float b8 = band(g.width * d8.px_per_m, &d8, 1.0f);
        float b15 = band(g.width * d15.px_per_m, &d15, 1.0f);
        check("band_tiny", b8 < 1e-4f && b15 < 2e-4f);
        check("band_grows_with_distance", b15 > 1.8f * b8);
        check("band_widens_with_q", band(g.width * d8.px_per_m, &d8, 2.0f) > 1.5f * b8);
        check("band_opens_at_138km",
              band(g.width * 0.00724f, &(View){ 0.00724f, 1.0f }, 1.0f) > 1.0f);
        /* at 20 m it is a hundredth of a degree, not a usable window */
        check("band_milli_degrees_at_20m",
              band(g.width * mid_v.px_per_m, &mid_v, 1.0f) < 2e-4f);
    }

    /* 8. sampling.  For 1% of the mean gap, 2 sigma is just under 2^16
          (59k), so 2^17 in the frame.  For the threshold itself it is
          1.1e8 blades, and for tau/8 it is 7.1e9, which does not even fit
          the int this returns -- hence the -2.  */
    check("err_at_64k", sample_error(65536) < 0.01f * 0.2637f);
    check("n_for_1pct", n_for_error(0.01f * 0.2637f) <= 65536
                           && n_for_error(0.01f * 0.2637f) > 32768);
    check("n_for_tau", samples_for_tau() > 100000000);
    check("n_for_below_tau_overflows", n_for_error(TAU / 8.0f) == -2);
    check("tau_is_below_a_level", TAU < LEVEL && (float)fabs(LEVEL - 1.0f / 2048.0f) < 1e-9f);

    /* 9. the estimator returns the mean difference and its error bar fits
          under the 1% target at n = 2^16 */
    {
        View v = { 20.0f, 1.0f };
        float psi[65536];
        unsigned s = 12345u;
        for (int i = 0; i < 65536; i++) {
            s ^= s << 13; s ^= s >> 17; s ^= s << 5;
            psi[i] = (float)(2.0 * M_PI * (s & 0xffff) / 65536.0);
        }
        Est e = { 0 };
        check("estimate_ok", estimate_diff(&g, &v, psi, 65536, &e) == 0);
        check("estimate_signed", e.diff > 0.0f);
        check("estimate_error_bar", sample_error(65536) < 0.01f * 0.2637f);
        check("estimate_clamped", e.q <= 1.0f && e.x <= 1.0f);
    }

    /* 10. billboard alpha.  To +-tau/2 it needs 2.7e8 texels, i.e. a
           16302-px square -- so at this threshold the alpha mean is not
           obtainable by brute-force counting, and has to come from the
           authored cutout's known coverage.  At one level q it is 4.15e6
           (a 2048^2 sheet), which is the number to use if tau is relaxed. */
    check("texels_for_tau", billboard_texels_needed(0.55f, TAU) > 2048.0 * 2048.0);
    check("texels_for_level", billboard_texels_needed(0.55f, LEVEL) < 2048.0 * 2048.0
                              && billboard_texels_needed(0.55f, LEVEL) > 1024.0 * 1024.0);
    check("mip_bias_midpoint", mip_alpha_bias(0.5f) == 0.0f && mip_alpha_bias(0.25f) == 0.125f);

    /* 11. why the unit may not be 1/255: the 8-bit sRGB step in linear
           light is not constant.  At mid grey it is 0.00365 (just under
           1/255, 7.5 levels); at white it is 0.0089 (over twice 1/255,
           18 levels).  An 8-bit buffer cannot carry a threshold that has to
           sit under a level, and 1/255 is not even a safe lower bound. */
    {
        double step = srgb_to_linear(0.5 + 1.0 / 255.0) - srgb_to_linear(0.5);
        check("srgb_mid_step", step < 1.0 / 255.0 && step > LEVEL * 7.0f);
        check("srgb_worst_step_at_white", srgb_worst_quantum() > 2.0f / 255.0f);
        check("srgb_worst_step_over_18_levels",
              srgb_worst_quantum() > 17.0f * LEVEL);
        check("srgb_step_vs_tau", step > 50.0f * TAU);
        check("srgb_roundtrip", fabs(linear_to_srgb(srgb_to_linear(0.37)) - 0.37) < 1e-9);
    }

    /* 12. stratifying by yaw bounds the residual by d_max * sqrt(Var f / K)
           per stratum.  At 20 m d_max is 2.98e-1, 4883 tau; Var f is 0.10,
           so one frame per stratum leaves 9.4e-2 and even 64 frames leave
           1.2e-2, still 191 tau.  At 138 km d_max is 2.2e-6 and the bound is
           7e-7, under tau.  The bound can only fall under tau where d_max has. */
    {
        Dom dom = { 0 };
        check("dominance_ok", dominance_bound(&g, &mid_v, 1, &dom) == 0);
        check("dominance_dmax_20m", dom.dmax > 0.2f);
        check("dominance_kappa_above_point_one", dom.kappa > 0.09f);
        check("dominance_bound_20m_above_tau", dom.bound > TAU);
        Dom dom64 = { 0 };
        check("dominance_shrinks_with_frames",
              dominance_bound(&g, &mid_v, 64, &dom64) == 0
              && dom64.bound < dom.bound / 7.0f);
        Dom far = { 0 };
        check("dominance_far_under_tau",
              dominance_bound(&g, &far_v, 1, &far) == 0 && far.bound < TAU);
        (void)dom64;
    }

    printf("coverage=%.6f\n", p);
    printf("sigma_diff=%.3f n_tau=%d n_tau8=%d\n",
           SIGMA_DIFF, samples_for_tau(), n_for_error(TAU / 8.0f));
    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
