
/* wake: the travelling gust wall of wind.c, with the still-air pocket behind
   a tree.  The wall keeps its phase

       phase = 2*pi*(along - v*t)/lambda

   and only its amplitude is reshaped:

       u(x,z,t) = [U0 + A*sin(phase)] * W(s,n)

   where s is the distance downstream of the trunk and n the offset across
   the wind.  W is 1 in the open field, 0 on the wake centreline inside the
   dead-air pocket, and climbs back to 1 once the wall has passed it.

   Two lengths set the shape (see wake/README.md):

       wake length      Lw = H * ln(U0/Ut)   dead air for s < Lw
       recovery length  Lr = H / I           deficit / e over every Lr

   U0/Ut is the approach wind over the speed at which grass only just starts
   to bend, H the tree height and I the turbulence intensity.  The wake is a
   standard Gaussian deficit across the wind, widening at a rate set by I. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct {
    float x, z;           /* trunk position on the ground */
    float height;         /* trunk to crown top, m */
    float crown_radius;   /* initial spread of the deficit, m */
} Tree;

/* Lw = H*ln(U0/Ut).  In the near wake the wind decays from U0 to the bending
   threshold Ut over one tree height, so the pocket is dead until it has done
   that many e-folds of decay.  A ratio of 1 means the approach wind is
   already at the threshold: no dead air.  Ratio < 1 is unphysical. */
static int wake_length(float height, float speed_ratio, float* out) {
    if (!out) return -1;
    if (height <= 0.0f) return -1;
    if (speed_ratio < 1.0f) return -2;
    *out = height * logf(speed_ratio);
    return 0;
}

/* Lr = H/I.  Turbulence mixes the deficit away on a turnover time of order
   H/(I*U0), and the wall carries the wake that far, so the deficit falls by
   1/e for every Lr the wall travels.  I is a fraction of the mean wind. */
static int recovery_distance(float height, float turbulence, float* out) {
    if (!out) return -1;
    if (height <= 0.0f) return -1;
    if (turbulence <= 0.0f || turbulence > 1.0f) return -2;
    *out = height / turbulence;
    return 0;
}

/* Fraction of the open-field wind that still reaches (s, n).  s is measured
   downwind from the trunk, n across the wind.  The Gaussian deficit has
   spread sigma(s) = R + I*s: the crown sets the width at the trunk, the
   turbulence widens it as the wall travels. */
static int wake_factor(float s, float n, const Tree* tree,
                       float speed_ratio, float turbulence, float* out) {
    if (!tree || !out) return -1;
    if (tree->height <= 0.0f) return -1;
    if (tree->crown_radius < 0.0f) return -2;
    float lw = 0.0f, lr = 0.0f;
    if (wake_length(tree->height, speed_ratio, &lw) != 0) return -3;
    if (recovery_distance(tree->height, turbulence, &lr) != 0) return -4;

    if (s <= 0.0f) { *out = 1.0f; return 0; }   /* upwind side is untouched */

    /* full deficit for one wake length, then an exponential recovery; the
       two pieces meet at 1, so W has no jump at s = Lw */
    float deficit = (s <= lw) ? 1.0f : expf(-(s - lw) / lr);

    float sigma = tree->crown_radius + turbulence * s;
    float q = n / sigma;
    float across = expf(-0.5f * q * q);          /* normalised gaussian */

    *out = 1.0f - deficit * across;
    return 0;
}

/* Wind at a point and time with any number of trees.  Each tree multiplies
   its own wake factor in: overlapping shadows deepen instead of adding wind
   back, so the field can never go negative.  With no trees the result is
   exactly wind.c's travelling wave.  dir_x/dir_z must be a unit vector. */
static int wind_with_wake(float x, float z, float t,
                          float dir_x, float dir_z,
                          float base, float gust_amp,
                          float gust_wavelength, float gust_speed,
                          const Tree* trees, int n_trees,
                          float speed_ratio, float turbulence,
                          float* out) {
    if (!out) return -1;
    if (gust_wavelength <= 0.0f || gust_speed < 0.0f) return -2;
    if (n_trees < 0) return -3;
    if (n_trees > 0 && !trees) return -4;

    float along = x * dir_x + z * dir_z;
    float phase = (along - gust_speed * t) / gust_wavelength * 2.0f * M_PI;
    float u = base + gust_amp * sinf(phase);

    for (int i = 0; i < n_trees; i++) {
        const Tree* tr = &trees[i];
        float dx = x - tr->x;
        float dz = z - tr->z;
        float s = dx * dir_x + dz * dir_z;       /* downstream from trunk */
        float n = -dx * dir_z + dz * dir_x;      /* across the wind */
        float w = 0.0f;
        if (wake_factor(s, n, tr, speed_ratio, turbulence, &w) != 0) return -5;
        u *= w;
    }

    *out = u;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* reference scene, matching wind.c's wave:
       8 m tree, 8 m/s wind over a 2 m/s bending threshold (ratio 4),
       turbulence intensity 0.2, crown spread 2.5 m,
       gust wavelength 10 m travelling at 5 m/s */
    const float H = 8.0f;
    const float ratio = 4.0f;
    const float I = 0.2f;
    const float base = 8.0f, amp = 2.0f, lambda = 10.0f, v = 5.0f;

    float lw = 0.0f;
    check("wake_len_ok", wake_length(H, ratio, &lw) == 0);
    check("wake_len_value", fabsf(lw - 11.090355f) < 1e-3f);   /* 8 ln 4 */
    float lw2 = 0.0f;
    check("wake_len_scales_height",
          wake_length(2.0f * H, ratio, &lw2) == 0 && fabsf(lw2 - 2.0f * lw) < 1e-4f);
    check("wake_len_grows_ratio", wake_length(H, 8.0f, &lw2) == 0 && lw2 > lw);
    check("wake_len_no_ratio", wake_length(H, 1.0f, &lw2) == 0 && lw2 == 0.0f);
    check("wake_len_one_height_per_efold",
          fabsf(lw - H * logf(ratio)) < 1e-5f);
    check("wake_len_bad_ratio", wake_length(H, 0.5f, &lw2) == -2);
    check("wake_len_bad_height", wake_length(0.0f, ratio, &lw2) == -1);

    float lr = 0.0f;
    check("recovery_ok", recovery_distance(H, I, &lr) == 0);
    check("recovery_value", fabsf(lr - 40.0f) < 1e-4f);        /* 8 / 0.2 */
    float lr2 = 0.0f;
    check("recovery_scales_height",
          recovery_distance(2.0f * H, I, &lr2) == 0 && fabsf(lr2 - 2.0f * lr) < 1e-4f);
    check("recovery_faster_when_turbulent",
          recovery_distance(H, 0.4f, &lr2) == 0 && fabsf(lr2 - 0.5f * lr) < 1e-4f);
    check("recovery_bad_zero", recovery_distance(H, 0.0f, &lr2) == -2);
    check("recovery_bad_high", recovery_distance(H, 1.5f, &lr2) == -2);

    Tree tree = { 0.0f, 0.0f, H, 2.5f };
    float w = 0.0f;

    /* upwind of the trunk nothing is blocked */
    check("upwind_open", wake_factor(-5.0f, 0.0f, &tree, ratio, I, &w) == 0 && w == 1.0f);

    /* dead air on the centreline for one full wake length */
    check("dead_air_at_trunk", wake_factor(0.5f, 0.0f, &tree, ratio, I, &w) == 0 && w == 0.0f);
    check("dead_air_at_end", wake_factor(lw, 0.0f, &tree, ratio, I, &w) == 0 && w == 0.0f);

    /* recovery is continuous at the end of the dead-air pocket */
    float before = 0.0f, after = 0.0f;
    wake_factor(lw - 1e-3f, 0.0f, &tree, ratio, I, &before);
    wake_factor(lw + 1e-3f, 0.0f, &tree, ratio, I, &after);
    check("recovery_continuous", fabsf(before - after) < 1e-3f);

    /* one recovery length past the pocket the deficit is down to 1/e */
    check("recovery_one_efold",
          wake_factor(lw + lr, 0.0f, &tree, ratio, I, &w) == 0 &&
          fabsf(w - (1.0f - expf(-1.0f))) < 1e-4f);
    check("recovery_95pct",
          wake_factor(lw + 3.0f * lr, 0.0f, &tree, ratio, I, &w) == 0 &&
          fabsf(w - (1.0f - expf(-3.0f))) < 1e-4f);

    /* monotone recovery downstream, never overshoots the open field */
    float w1 = 0.0f, w2 = 0.0f, w3 = 0.0f;
    wake_factor(lw + 10.0f, 0.0f, &tree, ratio, I, &w1);
    wake_factor(lw + 20.0f, 0.0f, &tree, ratio, I, &w2);
    wake_factor(lw + 30.0f, 0.0f, &tree, ratio, I, &w3);
    check("recovery_monotone", w1 < w2 && w2 < w3 && w3 < 1.0f);

    /* off to the side the grass keeps moving; the shadow widens downstream */
    check("shadow_edge_open",
          wake_factor(5.0f, 80.0f, &tree, ratio, I, &w) == 0 && w > 0.999f);
    float narrow = 0.0f, wide = 0.0f;
    wake_factor(12.0f, 5.0f, &tree, ratio, I, &narrow);
    wake_factor(60.0f, 5.0f, &tree, ratio, I, &wide);
    check("shadow_widens", wide > narrow);

    /* the deficit falls off smoothly across the wind */
    float core = 0.0f, flank = 0.0f, edge = 0.0f;
    wake_factor(lw + lr, 0.0f, &tree, ratio, I, &core);
    wake_factor(lw + lr, 2.0f, &tree, ratio, I, &flank);
    wake_factor(lw + lr, 10.0f, &tree, ratio, I, &edge);
    check("shadow_falls_off", core < flank && flank < edge);

    check("bad_crown", wake_factor(5.0f, 0.0f, &(Tree){0, 0, H, -1.0f}, ratio, I, &w) == -2);
    check("bad_height", wake_factor(5.0f, 0.0f, &(Tree){0, 0, 0.0f, 2.5f}, ratio, I, &w) == -1);
    check("bad_factor_ratio", wake_factor(5.0f, 0.0f, &tree, 0.5f, I, &w) == -3);
    check("bad_factor_turbulence", wake_factor(5.0f, 0.0f, &tree, ratio, 0.0f, &w) == -4);
    check("missing_out", wake_factor(5.0f, 0.0f, &tree, ratio, I, NULL) == -1);

    /* the full field */
    float u = 0.0f, ref = 0.0f;
    check("no_tree_matches_wind",
          wind_with_wake(3.0f, 2.0f, 1.3f, 1.0f, 0.0f, base, amp, lambda, v,
                         NULL, 0, ratio, I, &u) == 0);
    ref = base + amp * sinf((3.0f - v * 1.3f) / lambda * 2.0f * M_PI);
    check("no_tree_value", fabsf(u - ref) < 1e-5f);

    /* dead air: grass behind the tree does not move, at any phase */
    check("dead_zone_still",
          wind_with_wake(5.0f, 0.0f, 1.3f, 1.0f, 0.0f, base, amp, lambda, v,
                         &tree, 1, ratio, I, &u) == 0 && u == 0.0f);
    check("dead_zone_still_later_phase",
          wind_with_wake(5.0f, 0.0f, 9.7f, 1.0f, 0.0f, base, amp, lambda, v,
                         &tree, 1, ratio, I, &u) == 0 && u == 0.0f);

    /* upwind the wave is untouched */
    check("upwind_field_unchanged",
          wind_with_wake(-5.0f, 0.0f, 1.3f, 1.0f, 0.0f, base, amp, lambda, v,
                         &tree, 1, ratio, I, &u) == 0);
    ref = base + amp * sinf((-5.0f - v * 1.3f) / lambda * 2.0f * M_PI);
    check("upwind_value", fabsf(u - ref) < 1e-5f);

    /* one recovery length past the pocket the gust is 63% back */
    float xr = lw + lr;
    check("field_recovering",
          wind_with_wake(xr, 0.0f, 0.0f, 1.0f, 0.0f, base, amp, lambda, v,
                         &tree, 1, ratio, I, &u) == 0);
    ref = (base + amp * sinf(xr / lambda * 2.0f * M_PI)) * (1.0f - expf(-1.0f));
    check("field_recovering_value", fabsf(u - ref) < 1e-4f);

    /* the wall itself is unaffected: its crest still moves at 5 m/s inside
       the recovering stretch, only the amplitude has shrunk.  Probe far
       enough out that W is flat over the 1 m the wall covers in 0.2 s. */
    float wt1 = 0.0f, wt2 = 0.0f;
    float crest = lw + 10.0f * lr;
    wind_with_wake(crest, 0.0f, 0.0f, 1, 0, base, amp, lambda, v,
                   &tree, 1, ratio, I, &wt1);
    wind_with_wake(crest + v * 0.2f, 0.0f, 0.2f, 1, 0, base, amp, lambda, v,
                   &tree, 1, ratio, I, &wt2);
    check("wall_moves_with_wake", fabsf(wt1 - wt2) < 1e-3f);

    /* ten recovery lengths downstream the wall is back to full strength */
    float xf = lw + 10.0f * lr;
    check("field_recovered",
          wind_with_wake(xf, 0.0f, 0.0f, 1.0f, 0.0f, base, amp, lambda, v,
                         &tree, 1, ratio, I, &u) == 0);
    ref = base + amp * sinf(xf / lambda * 2.0f * M_PI);
    check("field_recovered_value", fabsf(u - ref) < 1e-3f);

    /* two trees whose shadows overlap: factors multiply, never add wind */
    Tree pair[2] = { { 0.0f, 0.0f, H, 2.5f }, { 30.0f, 0.0f, H, 2.5f } };
    float w_a = 0.0f, w_b = 0.0f;
    wake_factor(42.5f, 0.0f, &pair[0], ratio, I, &w_a);
    wake_factor(12.5f, 0.0f, &pair[1], ratio, I, &w_b);
    check("overlap_partial", w_a > 0.0f && w_b > 0.0f && w_a < 1.0f && w_b < 1.0f);
    float two = 0.0f;
    check("wakes_multiply",
          wind_with_wake(42.5f, 0.0f, 0.0f, 1, 0, 0.0f, 1.0f, lambda, v,
                         pair, 2, ratio, I, &two) == 0 &&
          fabsf(two - w_a * w_b) < 1e-5f);
    ref = 0.0f + 1.0f * sinf(42.5f / lambda * 2.0f * M_PI);
    check("wakes_product_value", fabsf(two - ref * w_a * w_b) < 1e-5f);

    check("bad_wavelength",
          wind_with_wake(0, 0, 0, 1, 0, base, amp, 0.0f, v, NULL, 0, ratio, I, &u) == -2);
    check("bad_speed",
          wind_with_wake(0, 0, 0, 1, 0, base, amp, lambda, -1.0f, NULL, 0, ratio, I, &u) == -2);
    check("bad_count",
          wind_with_wake(0, 0, 0, 1, 0, base, amp, lambda, v, NULL, -1, ratio, I, &u) == -3);
    check("missing_trees",
          wind_with_wake(0, 0, 0, 1, 0, base, amp, lambda, v, NULL, 1, ratio, I, &u) == -4);
    check("bad_tree_in_field",
          wind_with_wake(0, 0, 0, 1, 0, base, amp, lambda, v,
                         &(Tree){0, 0, H, 0.0f}, 1, 0.5f, I, &u) == -5);

    printf("wake_length_m=%.3f\n", lw);
    printf("recovery_distance_m=%.3f\n", lr);
    printf("full_recovery_95_m=%.3f\n", lw + 3.0f * lr);
    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
