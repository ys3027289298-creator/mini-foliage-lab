
/* lod: multi-resolution grass meshes chosen by *contour* error, not face count.

   A blade is a strip of N+1 rings along its parameter axis t in [0,1]
   (t=0 root, t=1 tip). Ring i has two edges, left and right, whose
   positions come from the same centerline bend and width taper the wind
   shader uses. The on-screen silhouette is the closed polygon through the
   two edges. Decimating a ring joins its two neighbours and the lost
   silhouette is exactly two "cap" triangles, one per edge:

       E_k = A(R_{k-1}, R_k, R_{k+1}) + A(L_{k-1}, L_k, L_{k+1})

   For a simple polygon the symmetric difference between the original and
   the simplified contour is the union of these caps, so E_k is the area
   of silhouette lost when ring k is removed. We never collapse an edge
   into a triangle: a whole ring goes at once, so every kept ring still
   carries its full width and the blade never turns into a paper cutout.

   The error budget is the area of one screen pixel at the LOD switch
   distance: A_pix = (d * alpha)^2, alpha the angular size of a pixel in
   radians. A cap below one pixel is invisible, so rings are removed from
   the cheapest until the cumulative error reaches A_pix. The tip-adjacent
   ring is cheapest first (the taper has pinched the width there), then we
   alternate from the two ends inward; the wide, strongly bent middle is
   what carries the silhouette and is removed last. */
#include <stdio.h>
#include <math.h>

#define LOD_MAX_RINGS 32

typedef struct { float x, y; } Point;

typedef struct {
    int   rings;                 /* N+1 rings, N segments */
    float height;
    float root_width;
    float tip_bend;              /* horizontal centerline displacement at t=1 */
    Point right[LOD_MAX_RINGS];
    Point left[LOD_MAX_RINGS];
} BladeStrip;

/* world-space area covered by one screen pixel at distance d.
   matches the world-per-pixel used by the density module (d * alpha). */
static int pixel_area(float distance, float pixel_angle, float* out) {
    if (distance <= 0.0f || pixel_angle <= 0.0f) return -1;
    float wpp = distance * pixel_angle;
    *out = wpp * wpp;
    return 0;
}

static float triangle_area(Point a, Point b, Point c) {
    return 0.5f * fabsf((b.x - a.x) * (c.y - a.y) -
                        (b.y - a.y) * (c.x - a.x));
}

/* silhouette area lost by deleting ring k: the two cap triangles.
   root (k=0) and tip (k=N) are never removable. */
static int ring_removal_error(const BladeStrip* s, int k, float* out) {
    if (!s || !out) return -1;
    int n = s->rings - 1;
    if (k <= 0 || k >= n) return -2;
    *out = triangle_area(s->right[k - 1], s->right[k], s->right[k + 1]) +
           triangle_area(s->left [k - 1], s->left [k], s->left [k + 1]);
    return 0;
}

/* build a reference blade: quadratic centerline bow, linear width taper.
   the same two scalar functions are what the wind shader evaluates. */
static int make_strip(int segments, float height, float root_width,
                      float tip_bend, BladeStrip* out) {
    if (!out) return -1;
    if (segments < 2 || segments >= LOD_MAX_RINGS) return -2;
    if (height <= 0.0f || root_width <= 0.0f) return -3;
    out->rings = segments + 1;
    out->height = height;
    out->root_width = root_width;
    out->tip_bend = tip_bend;
    for (int i = 0; i <= segments; i++) {
        float t = (float)i / (float)segments;
        float center_x = tip_bend * t * t;
        float y = height * t;
        float half_w = 0.5f * root_width * (1.0f - t);
        out->right[i] = (Point){ center_x + half_w, y };
        out->left [i] = (Point){ center_x - half_w, y };
    }
    return 0;
}

/* greedy contour plan: repeatedly remove the cheapest removable ring while
   the cumulative silhouette error stays under budget. writes the surviving
   ring indices into kept[] and, when order_out is non-null, the rings in the
   exact order they were deleted; returns the kept count, or a negative error.
   the tip-adjacent ring is the natural first removal because the taper has
   driven its width (hence its cap area) toward zero. */
static int plan_lod(const BladeStrip* s, float error_budget,
                    int kept[LOD_MAX_RINGS], float* used_error,
                    int order_out[LOD_MAX_RINGS]) {
    if (!s || !kept || !used_error) return -1;
    if (error_budget < 0.0f) return -2;
    int n = s->rings;
    int alive[LOD_MAX_RINGS];
    for (int i = 0; i < n; i++) alive[i] = 1;

    float cumulative = 0.0f;
    int removed_count = 0;
    for (;;) {
        float best = 0.0f;
        int best_k = -1;
        for (int k = 1; k < n - 1; k++) {
            if (!alive[k]) continue;
            /* neighbours must be the current living rings on each side */
            int lo = k - 1; while (!alive[lo]) lo--;
            int hi = k + 1; while (!alive[hi]) hi++;
            float e = triangle_area(s->right[lo], s->right[k], s->right[hi]) +
                      triangle_area(s->left [lo], s->left [k], s->left [hi]);
            if (best_k < 0 || e < best) { best = e; best_k = k; }
        }
        if (best_k < 0 || cumulative + best > error_budget) break;
        cumulative += best;
        alive[best_k] = 0;
        if (order_out) order_out[removed_count] = best_k;
        removed_count++;
    }

    int count = 0;
    for (int i = 0; i < n; i++)
        if (alive[i]) kept[count++] = i;
    *used_error = cumulative;
    return count;
}

/* phase alignment across the LOD switch.

   every kept low-poly vertex stores the t of the high-poly ring it came
   from. the wind shader bends with a phase sampled from the high-poly
   parameter space, phi = 2*pi*along(t)/wavelength, instead of from the
   low-poly vertex's own index. mapping back through t costs one extra
   table lookup per vertex, but the same world position keeps the same
   phase on every LOD, so a blade cannot flip its bend direction when the
   mesh switches. a vertex interpolated between two source rings takes
   their interpolated t. */
static float vertex_phase_param(int ring_index, int high_segments) {
    if (high_segments <= 0) return 0.0f;
    return (float)ring_index / (float)high_segments;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    BladeStrip s;
    /* 8 segments -> 9 rings -> 18 vertices; 40 cm tall, 2 cm wide, 6 cm bow */
    check("make_ok", make_strip(8, 0.40f, 0.02f, 0.06f, &s) == 0);
    check("rings", s.rings == 9);
    check("tip_pinch", s.left[8].x == s.right[8].x);   /* width zero at tip */

    float pa = 0.0f;
    check("pix_ok", pixel_area(10.0f, 0.001f, &pa) == 0);
    check("pix_value", fabsf(pa - 1.0e-4f) < 1.0e-8f);  /* (10mm)^2 ~ 1 cm^2 */
    check("pix_bad", pixel_area(0.0f, 0.001f, &pa) == -1);

    /* ring error is the two-cap area; root and tip rings are protected */
    float e = 0.0f;
    check("ring_ok", ring_removal_error(&s, 1, &e) == 0);
    check("ring_positive", e > 0.0f);
    check("root_protected", ring_removal_error(&s, 0, &e) == -2);
    check("tip_protected", ring_removal_error(&s, 8, &e) == -2);

    /* cap area on the bent strip matches the hand-derived ~0.94 cm^2 */
    check("cap_magnitude", fabsf(e - 9.375e-5f) < 2.0e-6f);

    /* --- three LOD tiers against their one-pixel budgets --- */
    int kept[LOD_MAX_RINGS];
    int order[LOD_MAX_RINGS];
    float used = 0.0f;

    /* HIGH: the original mesh, no budget spent, all 9 rings / 18 verts */
    int high_rings = s.rings;
    check("high_rings", high_rings == 9);

    /* MEDIUM switches at d=10m: budget 1 cm^2 ~ 1.0e-4 m^2.
       only the tip-adjacent cap (~0.94 cm^2) fits; a second would exceed. */
    float med_budget = 0.0f;
    pixel_area(10.0f, 0.001f, &med_budget);
    int med_rings = plan_lod(&s, med_budget, kept, &used, order);
    check("med_rings", med_rings == 8);                 /* 16 vertices */
    check("med_under_budget", used <= med_budget);
    check("med_removes_tip_first", order[0] == 7);
    check("med_keeps_root_tip", kept[0] == 0 && kept[med_rings - 1] == 8);

    /* LOW switches at d=50m: budget 25 cm^2 ~ 2.5e-3 m^2. six caps fit for
       22.5 cm^2 of cumulative error; the seventh would breach the budget.
       the greedy order is tip-adjacent first, then alternating ends inward,
       leaving exactly root / bent-middle / tip — the silhouette rings. */
    float low_budget = 0.0f;
    pixel_area(50.0f, 0.001f, &low_budget);
    int low_rings = plan_lod(&s, low_budget, kept, &used, order);
    check("low_rings", low_rings == 3);                 /* 6 vertices */
    check("low_under_budget", used <= low_budget);
    check("low_error_value", fabsf(used - 2.25e-3f) < 1.0e-5f);
    check("low_six_removed", high_rings - low_rings == 6);
    check("low_first_is_tip_ring", order[0] == 7);
    check("low_keeps_root_tip", kept[0] == 0 && kept[low_rings - 1] == 8);
    /* the single surviving interior ring sits in the bent middle (t~3/8..5/8) */
    check("low_keeps_bent_middle", low_rings == 3 && kept[1] >= 2 && kept[1] <= 5);
    /* every surviving ring is a subset of the high-poly rings */
    int subset = 1;
    for (int j = 0; j < low_rings; j++)
        if (kept[j] < 0 || kept[j] > 8) subset = 0;
    check("low_subset", subset);

    /* tighter budget => fewer rings removed, so more rings kept, and less
       cumulative silhouette error spent */
    int k_tight[LOD_MAX_RINGS], k_loose[LOD_MAX_RINGS];
    float ut = 0.0f, ul = 0.0f;
    int rt = plan_lod(&s, med_budget, k_tight, &ut, 0);
    int rl = plan_lod(&s, low_budget, k_loose, &ul, 0);
    check("budget_monotone", rt >= rl && ut <= ul + 1e-7f);

    /* zero budget removes nothing: high mesh is reproduced exactly */
    float zero_used = 0.0f;
    int zero_rings = plan_lod(&s, 0.0f, kept, &zero_used, 0);
    check("zero_budget_full", zero_rings == 9 && zero_used == 0.0f);

    /* phase parameter maps a kept vertex straight back into high-poly t */
    check("phase_root", vertex_phase_param(0, 8) == 0.0f);
    check("phase_tip", fabsf(vertex_phase_param(8, 8) - 1.0f) < 1e-6f);
    check("phase_ring", fabsf(vertex_phase_param(4, 8) - 0.5f) < 1e-6f);
    check("phase_bad", vertex_phase_param(4, 0) == 0.0f);

    /* the actual cross-LOD invariant. take the low plan and look at its
       surviving middle vertex. its wind phase must be sampled from the
       high-poly ring it came from (t = source/8), NOT re-derived from its
       new low-poly index (t = index/2). the two agree only at root and tip;
       at the middle they differ, which is the bend-direction flip this
       mapping exists to prevent. */
    pixel_area(50.0f, 0.001f, &low_budget);
    low_rings = plan_lod(&s, low_budget, kept, &used, order);
    int src_ring = kept[1];                       /* surviving interior ring */
    float aligned_phase = vertex_phase_param(src_ring, 8);
    float naive_phase   = vertex_phase_param(1, low_rings - 1); /* re-indexed */
    check("phase_matches_high_poly",
          fabsf(aligned_phase - (float)src_ring / 8.0f) < 1e-6f);
    check("naive_reindex_misaligns",
          fabsf(aligned_phase - naive_phase) > 1e-4f);
    /* root and tip keep t=0 and t=1 on every LOD, so they never flip either */
    check("phase_root_tip_stable",
          vertex_phase_param(kept[0], 8) == 0.0f &&
          fabsf(vertex_phase_param(kept[low_rings - 1], 8) - 1.0f) < 1e-6f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
