/* canopy: edge alpha of a grass canopy as a function of normalised height
 * v (0 at the ground, 1 at the silhouette top) and view elevation above the
 * horizontal, theta.
 *
 * The canopy is treated as a slab of leaves with a vertical density profile
 * p(v).  A view ray at elevation theta crosses an optical path proportional
 * to 1/sin(theta); the leaf area accumulated from the top of the canopy down
 * to height v, as a fraction of the total, is
 *
 *     S(v) = ((1-b) Q((mu_low-v)/sigma_low) + b Q((mu_high-v)/sigma_high)
 *             - S_1) / (S_0 - S_1)
 *
 * where Q is the standard normal upper tail and S_0, S_1 normalise the tails
 * over [0,1] so that S(0)=1, S(1)=0.  b is the weight of the upper layer.
 *
 *     alpha(v,theta) = 1 - exp(-G*LAI*S(v)/sin(theta))
 *
 * b -> 0 is the northern single dense layer near the top: alpha falls from
 * the top to near zero within a few percent of v, a hard edge.  b > 0 splits
 * the profile into two layers: alpha stays high through the middle, a soft
 * see-through edge.  Both b and LAI vary with latitude, and sigma_low widens
 * slightly in the north; the difference in edge shape falls out of the
 * distribution, not out of a separate blend knob.
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* mean absolute cosine between a leaf normal and the view direction.
 * 0.5 is the isotropic value, the usual stand-in when leaf orientation is
 * not tracked. */
#define G_LEAF 0.5f

#define MU_LOW   0.30f   /* centre of the lower layer, in v */
#define MU_HIGH  0.86f   /* centre of the upper layer */
#define SIG_HIGH 0.060f

/* cadence of the north-south transitions, in degrees of latitude */
#define CHI_B     5.0f
#define CHI_LAI   6.0f
#define CHI_SIG   5.0f

typedef struct {
    float b;          /* weight of the upper (dense) layer, 0..1 */
    float sig_low;    /* spread of the lower layer */
} Profile;

static float logisticf(float x) { return 1.0f / (1.0f + expf(-x)); }

static float clampf(float x, float lo, float hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

static int check_lat(float lat_deg) {
    return (lat_deg < -90.0f || lat_deg > 90.0f) ? -2 : 0;
}

/* latitude -> mixture weight: 0.70 south of ~25N, ~0 by 45N */
static int b_of_latitude(float lat_deg, float* out) {
    if (!out) return -1;
    if (check_lat(lat_deg)) return -2;
    *out = 0.70f * logisticf((30.0f - lat_deg) / CHI_B);
    return 0;
}

/* latitude -> leaf area index: 2.4 north of ~36N, 1.4 south of ~24N */
static int lai_of_latitude(float lat_deg, float* out) {
    if (!out) return -1;
    if (check_lat(lat_deg)) return -2;
    *out = 1.40f + 1.00f * logisticf((lat_deg - 30.0f) / CHI_LAI);
    return 0;
}

/* latitude -> lower-layer spread: 0.13 south, 0.10 north */
static int sig_low_of_latitude(float lat_deg, float* out) {
    if (!out) return -1;
    if (check_lat(lat_deg)) return -2;
    *out = 0.13f - 0.030f * logisticf((lat_deg - 32.0f) / CHI_SIG);
    return 0;
}

/* fill both latitude-driven shape parameters */
static int profile_of_latitude(float lat_deg, Profile* p) {
    if (!p) return -1;
    int rc = b_of_latitude(lat_deg, &p->b);
    if (rc) return rc;
    return sig_low_of_latitude(lat_deg, &p->sig_low);
}

static float tail_Q(float z) { return 0.5f * erfcf(z / 1.41421356237f); }

static float profile_raw(const Profile* p, float v) {
    return (1.0f - p->b) * tail_Q((MU_LOW - v) / p->sig_low)
         + p->b * tail_Q((MU_HIGH - v) / SIG_HIGH);
}

/* fraction of the canopy area above normalised height v, normalised so the
 * profile runs from 1 at the ground to 0 at the top */
static float profile_S(const Profile* p, float v) {
    float s0 = profile_raw(p, 0.0f);
    float s1 = profile_raw(p, 1.0f);
    return (profile_raw(p, v) - s1) / (s0 - s1);
}

/* fraction of full coverage at that height and view angle */
static float alpha_of_S(float S, float lai, float theta_deg) {
    float st = sinf(theta_deg * (float)M_PI / 180.0f);
    if (st < 1e-4f) st = 1e-4f;
    return 1.0f - expf(-G_LEAF * lai * S / st);
}

static int alpha_at(const Profile* p, float lai, float v, float theta_deg, float* out) {
    if (!p || !out) return -1;
    if (v < 0.0f || v > 1.0f) return -2;
    if (theta_deg <= 0.0f || theta_deg > 90.0f) return -3;
    if (lai <= 0.0f) return -4;
    *out = alpha_of_S(profile_S(p, clampf(v, 0.0f, 1.0f)), lai, theta_deg);
    return 0;
}

/* how far below the silhouette top the coverage has to drop before the edge
 * closes.  alpha falls monotonically with v, so the height where it is 10%
 * of the ground value sits above the height where it is 90%.  The gap
 * between them, v10 - v90, is the edge width in v: near zero is a hard edge,
 * large is a soft see-through one. */
static int edge_width(const Profile* p, float lai, float theta_deg, float* out) {
    if (!p || !out) return -1;
    if (theta_deg <= 0.0f || theta_deg > 90.0f) return -2;
    if (lai <= 0.0f) return -3;
    float a_ground = 0.0f;
    if (alpha_at(p, lai, 0.0f, theta_deg, &a_ground) != 0) return -4;
    float v10 = 1.0f, v90 = 1.0f;
    float lo = 0.0f, hi = 1.0f;
    for (int i = 0; i < 40; i++) {
        float m = 0.5f * (lo + hi);
        if (alpha_of_S(profile_S(p, m), lai, theta_deg) > 0.10f * a_ground) lo = m;
        else hi = m;
    }
    v10 = 0.5f * (lo + hi);
    lo = 0.0f; hi = 1.0f;
    for (int i = 0; i < 40; i++) {
        float m = 0.5f * (lo + hi);
        if (alpha_of_S(profile_S(p, m), lai, theta_deg) > 0.90f * a_ground) lo = m;
        else hi = m;
    }
    v90 = 0.5f * (lo + hi);
    *out = v10 - v90;
    return 0;
}

static int edge_at_latitude(float lat_deg, float theta_deg, float* out) {
    if (!out) return -1;
    Profile p;
    float lai = 0.0f;
    int rc = profile_of_latitude(lat_deg, &p);
    if (rc) return rc;
    rc = lai_of_latitude(lat_deg, &lai);
    if (rc) return rc;
    return edge_width(&p, lai, theta_deg, out);
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    float b = 0.0f, lai = 0.0f, sl = 0.0f;

    check("b_ok", b_of_latitude(45.0f, &b) == 0);
    check("b_north_hard", b < 0.05f);
    b_of_latitude(23.0f, &b);
    check("b_south_two_layer", b > 0.50f && b < 0.62f);
    b_of_latitude(35.0f, &b);
    check("b_monotone", b > 0.10f && b < 0.30f);
    check("b_bad_lat", b_of_latitude(100.0f, &b) == -2);

    check("lai_ok", lai_of_latitude(30.0f, &lai) == 0);
    lai_of_latitude(45.0f, &lai);
    check("lai_north_high", lai > 2.2f && lai < 2.5f);
    lai_of_latitude(23.0f, &lai);
    check("lai_south_low", lai > 1.4f && lai < 1.7f);
    check("lai_bad_lat", lai_of_latitude(-95.0f, &lai) == -2);

    check("sig_ok", sig_low_of_latitude(30.0f, &sl) == 0);
    sig_low_of_latitude(45.0f, &sl);
    check("sig_north_tight", sl > 0.095f && sl < 0.11f);
    sig_low_of_latitude(23.0f, &sl);
    check("sig_south_wide", sl > 0.12f && sl < 0.13f);

    Profile pn, ps;
    check("profile_fill", profile_of_latitude(45.0f, &pn) == 0);
    profile_of_latitude(23.0f, &ps);
    float s0 = profile_S(&pn, 0.0f), s1 = profile_S(&pn, 1.0f);
    check("profile_top_bottom", s0 > 0.999f && s1 < 0.001f);
    check("profile_falls", profile_S(&pn, 0.4f) > profile_S(&pn, 0.6f));

    float a = 0.0f;
    check("alpha_ok", alpha_at(&pn, 2.3f, 0.1f, 30.0f, &a) == 0);
    check("alpha_range", a > 0.0f && a <= 1.0f);
    float a_low = 0.0f, a_high = 0.0f;
    alpha_at(&pn, 2.3f, 0.5f, 20.0f, &a_low);
    alpha_at(&pn, 2.3f, 0.5f, 60.0f, &a_high);
    check("alpha_grazing_more", a_low > a_high);
    float prev = 2.0f;
    int mono = 1;
    for (int i = 0; i <= 10; i++) {
        alpha_at(&pn, 2.3f, 0.1f * (float)i, 30.0f, &a);
        if (a > prev + 1e-5f) mono = 0;
        prev = a;
    }
    check("alpha_monotone_in_v", mono);
    check("alpha_bad_v", alpha_at(&pn, 2.3f, 1.5f, 30.0f, &a) == -2);
    check("alpha_bad_theta", alpha_at(&pn, 2.3f, 0.5f, 0.0f, &a) == -3);
    check("alpha_bad_lai", alpha_at(&pn, 0.0f, 0.5f, 30.0f, &a) == -4);

    /* the point of the exercise: one peak is a hard edge, two a soft one */
    float w_n = 0.0f, w_s = 0.0f;
    check("edge_ok", edge_width(&pn, 2.3f, 30.0f, &w_n) == 0);
    edge_width(&ps, 1.6f, 30.0f, &w_s);
    check("north_hard_edge", w_n < 0.40f);
    check("south_soft_edge", w_s > 0.60f);
    check("south_softer", w_s > 1.8f * w_n);

    /* the same alpha parameter cannot serve both: using the northern set at
     * 23N leaves alpha at mid-height off by over 60%, and the reverse. */
    float a_south_mid = 0.0f, a_north_mid = 0.0f;
    alpha_at(&ps, 1.6f, 0.5f, 30.0f, &a_south_mid);
    alpha_at(&pn, 2.3f, 0.5f, 30.0f, &a_north_mid);
    check("one_set_fails_south", fabsf(a_north_mid - a_south_mid) / a_south_mid > 0.5f);
    check("one_set_fails_north", fabsf(a_south_mid - a_north_mid) / a_north_mid > 0.5f);

    /* piecewise-constant sets break down in between: two nearest anchors at
     * 36N put alpha more than 20% off the latitude-interpolated value */
    float a_36 = 0.0f;
    Profile p36;
    profile_of_latitude(36.0f, &p36);
    lai_of_latitude(36.0f, &lai);
    alpha_at(&p36, lai, 0.5f, 30.0f, &a_36);
    check("two_sets_not_enough", fabsf(a_north_mid - a_36) / a_36 > 0.2f &&
                                 fabsf(a_south_mid - a_36) / a_36 > 0.2f);

    /* latitude interpolation is continuous at the anchors: no jump between
     * neighbouring degrees */
    float e45 = 0.0f, e46 = 0.0f, e451 = 0.0f;
    check("edge_interp_ok", edge_at_latitude(45.0f, 30.0f, &e45) == 0);
    edge_at_latitude(46.0f, 30.0f, &e46);
    edge_at_latitude(45.1f, 30.0f, &e451);
    check("edge_smooth", fabsf(e45 - e46) < 0.03f && fabsf(e45 - e451) < 0.01f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
