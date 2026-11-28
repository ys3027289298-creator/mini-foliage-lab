
/* root: grass roots meeting a tree's root collar.

   The grass roots sit on the terrain height; the tree is placed from its own
   sampled height.  With dt the terrain sample spacing, dp_xy the horizontal
   placement precision and dp_z the vertical one, the horizontal mismatch is
   hypot(dt, dp_xy); the slope turns it into a height mismatch, while dp_z adds
   directly.  The composite height error is

       e(slope) = hypot( tan(slope) * hypot(dt, dp_xy), dp_z )

   The seam is closed by a local sink plus an outward radial push, both scaled
   from e: sink = 1.5 e leaves the blade feet under the collar surface, and
   push = e moves them clear of it.  The push follows the collar normal.  On a
   concave part of the collar (signed curvature k, outward normal) the offset
   compresses the spacing along the collar by (1 - push * |k|); bunching shows
   once that exceeds BUNCH_K, so push is capped at BUNCH_K * R for collar
   radius R, and the visibility threshold is curvature > BUNCH_K / push. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* terrain sample spacing and tree placement precision, in metres */
static const float DT = 0.04f;
static const float DP_XY = 0.008f;
static const float DP_Z = 0.0f;   /* height is raycast on the terrain */

/* sink as a multiple of e, push as a multiple of e */
static const float SINK_K = 1.5f;
static const float PUSH_K = 1.0f;
/* bunching is visible once the push compresses collar spacing by this much */
static const float BUNCH_K = 0.25f;

typedef struct {
    float sink;   /* depth at the collar edge, m */
    float push;   /* outward radial displacement at the collar edge, m */
} Correction;

typedef struct {
    float slope;
    float height_err;   /* e, m */
    float sink;
    float push;
    float bunch_curv;   /* curvature above which bunching shows, 1/m (0 = none) */
} SlopeRow;

/* composite placement error in height, general form */
static int composite_error(float slope, float dt, float dp_xy, float dp_z, float* out) {
    if (!out) return -1;
    if (slope < 0.0f || slope >= 0.5f * M_PI) return -2;
    if (dt < 0.0f || dp_xy < 0.0f || dp_z < 0.0f) return -3;
    float horizontal = tanf(slope) * hypotf(dt, dp_xy);
    *out = hypotf(horizontal, dp_z);
    return 0;
}

/* the module's defaults */
static int height_error(float slope, float* out) {
    return composite_error(slope, DT, DP_XY, DP_Z, out);
}

/* sink and push sized from the slope's height error */
static int correction(float slope, Correction* out) {
    if (!out) return -1;
    float e = 0.0f;
    if (height_error(slope, &e) != 0) return -2;
    out->sink = SINK_K * e;
    out->push = PUSH_K * e;
    return 0;
}

/* push after the curvature cap: never more than BUNCH_K * radius */
static int push_capped(float push, float radius, float* out) {
    if (!out) return -1;
    if (push < 0.0f || radius < 0.0f) return -2;
    *out = fminf(push, BUNCH_K * radius);
    return 0;
}

/* curvature at which a push amplitude starts to show bunching;
   returns 0 for a zero push, with both outputs zeroed */
static int bunching_curvature(float push, float* curvature, float* radius) {
    if (!curvature || !radius) return -1;
    if (push < 0.0f) return -2;
    if (push == 0.0f) { *curvature = 0.0f; *radius = 0.0f; return 0; }
    *curvature = BUNCH_K / push;
    *radius = push / BUNCH_K;
    return 0;
}

/* spacing ratio along a concave collar after an outward push: 1 - push/R.
   the geometric source of the curvature cap */
static int spacing_ratio(float radius, float push, float* out) {
    if (!out) return -1;
    if (radius <= 0.0f || push < 0.0f) return -2;
    if (push >= radius) return -3;
    *out = 1.0f - push / radius;
    return 0;
}

static const float SLOPES[3] = { 0.0f, 10.0f * M_PI / 180.0f, 30.0f * M_PI / 180.0f };
static const float SLOPE_DEG[3] = { 0.0f, 10.0f, 30.0f };

static int slope_table(SlopeRow rows[3]) {
    if (!rows) return -1;
    for (int i = 0; i < 3; i++) {
        Correction c;
        if (correction(SLOPES[i], &c) != 0) return -2;
        rows[i].slope = SLOPE_DEG[i];
        if (height_error(SLOPES[i], &rows[i].height_err) != 0) return -3;
        rows[i].sink = c.sink;
        rows[i].push = c.push;
        if (bunching_curvature(c.push, &rows[i].bunch_curv, &(float){0.0f}) != 0) return -4;
    }
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    float e = 0.0f;
    check("err_ok", height_error(0.0f, &e) == 0);
    check("err_flat_zero", e == 0.0f);

    float e10 = 0.0f, e30 = 0.0f;
    height_error(10.0f * M_PI / 180.0f, &e10);
    height_error(30.0f * M_PI / 180.0f, &e30);
    check("err_slope_positive", e10 > 0.0f && e30 > 0.0f);
    check("err_grows_with_slope", e30 > e10);
    /* with dp_z = 0 the slope only enters through tan() */
    check("err_ratio_is_tan_ratio",
          fabsf(e30 / e10 - tanf(30.0f * M_PI / 180.0f) / tanf(10.0f * M_PI / 180.0f)) < 1e-5f);
    check("err_matches_formula",
          fabsf(e10 - tanf(10.0f * M_PI / 180.0f) * hypotf(DT, DP_XY)) < 1e-6f);
    check("err_bad_slope", height_error(-0.1f, &e) == -2);
    check("err_bad_out", height_error(0.1f, NULL) == -1);

    /* a vertical placement error is not amplified by slope: flat terrain
       still has a seam when the tree is not raycast onto the terrain */
    float flat_dpz = 0.0f;
    check("dpz_flat_nonzero",
          composite_error(0.0f, DT, DP_XY, 0.01f, &flat_dpz) == 0 && flat_dpz == 0.01f);
    float steep_dpz = 0.0f;
    composite_error(M_PI / 6.0f, DT, DP_XY, 0.01f, &steep_dpz);
    check("dpz_adds_in_quadrature",
          fabsf(steep_dpz - hypotf(tanf(M_PI / 6.0f) * hypotf(DT, DP_XY), 0.01f)) < 1e-6f);

    Correction c;
    check("corr_ok", correction(0.0f, &c) == 0);
    check("corr_flat_noop", c.sink == 0.0f && c.push == 0.0f);
    correction(30.0f * M_PI / 180.0f, &c);
    check("corr_push_tracks_err", fabsf(c.push - e30) < 1e-6f);
    check("corr_sink_margin", fabsf(c.sink - SINK_K * e30) < 1e-6f);
    check("corr_sink_covers_push", c.sink > c.push);

    float out = 0.0f;
    check("cap_wide_unchanged", push_capped(0.01f, 1.0f, &out) == 0 && out == 0.01f);
    check("cap_tight_limited",
          push_capped(0.01f, 0.01f, &out) == 0 && fabsf(out - BUNCH_K * 0.01f) < 1e-7f);
    check("cap_bad_radius", push_capped(0.01f, -1.0f, &out) == -2);

    float k = 0.0f, r = 0.0f;
    check("bunch_ok", bunching_curvature(0.02f, &k, &r) == 0);
    check("bunch_curv_value", fabsf(k - BUNCH_K / 0.02f) < 1e-5f);
    check("bunch_radius_value", fabsf(r - 0.02f / BUNCH_K) < 1e-6f);
    check("bunch_inverse", fabsf(r * k - 1.0f) < 1e-5f);
    check("bunch_zero_push", bunching_curvature(0.0f, &k, &r) == 0 && k == 0.0f && r == 0.0f);

    /* geometric check: at the threshold radius the offset compression is
       exactly BUNCH_K, and the cap keeps it from going past that */
    bunching_curvature(0.02f, &k, &r);
    float ratio = 0.0f;
    check("ratio_at_threshold",
          spacing_ratio(r, 0.02f, &ratio) == 0 && fabsf(ratio - (1.0f - BUNCH_K)) < 1e-6f);
    float capped = 0.0f;
    push_capped(0.05f, r, &capped);
    spacing_ratio(r, capped, &ratio);
    check("cap_keeps_ratio", ratio >= 1.0f - BUNCH_K - 1e-6f);

    SlopeRow rows[3];
    check("table_ok", slope_table(rows) == 0);
    check("table_rows_ordered", rows[0].height_err < rows[1].height_err &&
                                rows[1].height_err < rows[2].height_err);
    check("table_sink_ordered", rows[0].sink < rows[1].sink && rows[1].sink < rows[2].sink);
    check("table_flat_no_bunch", rows[0].bunch_curv == 0.0f);
    check("table_steep_lower_threshold", rows[2].bunch_curv < rows[1].bunch_curv);

    printf("dt_mm=%.1f dp_xy_mm=%.1f dp_z_mm=%.1f sink_k=%.2f push_k=%.2f bunch_k=%.2f\n",
           DT * 1000.0f, DP_XY * 1000.0f, DP_Z * 1000.0f, SINK_K, PUSH_K, BUNCH_K);
    for (int i = 0; i < 3; i++) {
        printf("slope_deg=%.0f height_err_mm=%.2f sink_mm=%.2f push_mm=%.2f "
               "bunch_curv_per_m=%.1f\n",
               rows[i].slope,
               rows[i].height_err * 1000.0f,
               rows[i].sink * 1000.0f,
               rows[i].push * 1000.0f,
               rows[i].bunch_curv);
    }

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
