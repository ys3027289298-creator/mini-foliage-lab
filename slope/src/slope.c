
/* slope: grass on an incline.
 *
 * On flat ground every blade assumes world-up: the root axis, the wind
 * bending plane and the lighting normal all use the vertical.  On a slope
 * that assumption breaks three ways:
 *   1. root axis stays vertical while the ground tilts -> the root hangs
 *      in the air instead of growing out of the surface;
 *   2. the bend direction stays horizontal, and on a slope half of the
 *      horizontal azimuths point into the surface -> blades pierce it;
 *   3. the lighting normal stays vertical while the terrain normal tilts
 *      -> grass and ground are lit as two separate pieces.
 * All three are the same bug: the blade frame does not follow the surface.
 * The fix everywhere is the slope normal: up = normal, bend plane =
 * tangent plane, shading normal = surface normal.
 *
 * Convention: 2-D section, x horizontal, y up.  A slope of angle theta
 * rises toward -x, so its outward normal is n = (-sin theta, cos theta)
 * and its uphill tangent is t = (cos theta, sin theta). */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct { float x, y; } Vec2;

static int valid_slope(float theta) { return fabsf(theta) < M_PI / 2.0f; }

/* outward surface normal of a slope of angle theta */
static int slope_normal(float theta, Vec2* out) {
    if (!out) return -1;
    if (!valid_slope(theta)) return -2;
    out->x = -sinf(theta);
    out->y = cosf(theta);
    return 0;
}

/* uphill surface tangent (unit length, perpendicular to the normal) */
static int slope_tangent(float theta, Vec2* out) {
    if (!out) return -1;
    if (!valid_slope(theta)) return -2;
    out->x = cosf(theta);
    out->y = sinf(theta);
    return 0;
}

/* angle between two unit vectors, in degrees */
static int angle_between(Vec2 a, Vec2 b, float* out) {
    if (!out) return -1;
    float la = sqrtf(a.x * a.x + a.y * a.y);
    float lb = sqrtf(b.x * b.x + b.y * b.y);
    if (la == 0.0f || lb == 0.0f) return -2;
    float d = (a.x * b.x + a.y * b.y) / (la * lb);
    if (d > 1.0f) d = 1.0f;
    if (d < -1.0f) d = -1.0f;
    *out = acosf(d) * 180.0f / M_PI;
    return 0;
}

/* component of a horizontal wind direction along the surface normal.
 * negative means the bend pushes the blade into the slope */
static int normal_component(Vec2 dir, Vec2 normal, float* out) {
    if (!out) return -1;
    if (sqrtf(normal.x * normal.x + normal.y * normal.y) == 0.0f) return -2;
    *out = dir.x * normal.x + dir.y * normal.y;
    return 0;
}

/* project the wind direction onto the tangent plane so the blade bends
 * along the surface instead of through it: p = h - (h.n) n */
static int project_to_tangent(Vec2 dir, Vec2 normal, Vec2* out) {
    if (!out) return -1;
    float nl = sqrtf(normal.x * normal.x + normal.y * normal.y);
    if (nl == 0.0f) return -2;
    float d = (dir.x * normal.x + dir.y * normal.y) / (nl * nl);
    Vec2 p = { dir.x - d * normal.x, dir.y - d * normal.y };
    if (sqrtf(p.x * p.x + p.y * p.y) == 0.0f) return -3;
    *out = p;
    return 0;
}

/* width of the normal blend band at a slope edge.  The normal rotates by
 * theta over the band, and neighbouring blades spaced L apart may differ
 * in lean by at most max_lean (radians): W = theta * L / max_lean */
static int smoothing_width(float theta, float spacing, float max_lean, float* out) {
    if (!out) return -1;
    if (!valid_slope(theta) || theta < 0.0f) return -2;
    if (spacing <= 0.0f) return -3;
    if (max_lean <= 0.0f || max_lean > M_PI / 2.0f) return -4;
    *out = theta * spacing / max_lean;
    return 0;
}

/* normal blended across the band: flat ground up to edge, full slope
 * normal once edge + width is reached, linear angle in between */
static int blended_normal(float x, float edge, float width, float theta, Vec2* out) {
    if (!out) return -1;
    if (width <= 0.0f) return -2;
    if (!valid_slope(theta)) return -3;
    float d = (x - edge) / width;
    if (d < 0.0f) d = 0.0f;
    if (d > 1.0f) d = 1.0f;
    float ts = theta * d;
    out->x = -sinf(ts);
    out->y = cosf(ts);
    return 0;
}

/* density multiplier for scattering on a slope.  Real surface area is
 * larger than its horizontal projection by sec theta, so points placed
 * per projected square metre must be multiplied by the same ratio */
static int density_factor(float theta, float* out) {
    if (!out) return -1;
    if (!valid_slope(theta)) return -2;
    *out = 1.0f / cosf(theta);
    return 0;
}

/* fraction by which slope density falls below flat ground when only the
 * orientation is fixed: points follow projected area, so the density per
 * real square metre drops by 1 - cos theta */
static int direction_only_gap(float theta, float* out) {
    if (!out) return -1;
    if (!valid_slope(theta)) return -2;
    *out = 1.0f - cosf(theta);
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    const float theta = M_PI / 6.0f;   /* 30-degree representative slope */
    Vec2 n = {0}, t = {0};

    /* frame: normal and tangent are unit and perpendicular */
    check("normal_ok", slope_normal(theta, &n) == 0);
    check("tangent_ok", slope_tangent(theta, &t) == 0);
    check("normal_unit", fabsf(n.x * n.x + n.y * n.y - 1.0f) < 1e-6f);
    check("tangent_unit", fabsf(t.x * t.x + t.y * t.y - 1.0f) < 1e-6f);
    check("frame_orthogonal", fabsf(n.x * t.x + n.y * t.y) < 1e-6f);
    check("normal_value", fabsf(n.x + 0.5f) < 1e-6f && fabsf(n.y - 0.8660254f) < 1e-6f);

    Vec2 flat_n = {0}, flat_t = {0};
    slope_normal(0.0f, &flat_n);
    slope_tangent(0.0f, &flat_t);
    check("flat_normal_is_up", flat_n.x == 0.0f && flat_n.y == 1.0f);
    check("flat_tangent_is_horizontal", flat_t.x == 1.0f && flat_t.y == 0.0f);
    check("bad_slope", slope_normal(M_PI / 2.0f, &n) == -2);

    /* deviation 1: root axis -- world up vs slope normal */
    Vec2 up = {0.0f, 1.0f};
    float root_dev = 0.0f;
    angle_between(up, n, &root_dev);
    check("root_deviation_30", fabsf(root_dev - 30.0f) < 1e-4f);

    /* deviation 2: bend direction -- horizontal vs tangent plane */
    Vec2 downhill = {1.0f, 0.0f};
    float bend_dev = 0.0f;
    angle_between(downhill, t, &bend_dev);
    check("bend_deviation_30", fabsf(bend_dev - 30.0f) < 1e-4f);

    float into = 0.0f;
    normal_component(downhill, n, &into);
    check("bend_pierces_slope", into < 0.0f && fabsf(into + 0.5f) < 1e-6f);

    /* scanning the full horizontal azimuth, exactly half pierces the slope */
    int piercing = 0, samples = 360;
    for (int i = 0; i < samples; i++) {
        float a = 2.0f * M_PI * i / samples;
        Vec2 h = { cosf(a), sinf(a) };
        float c = 0.0f;
        normal_component(h, n, &c);
        if (c < 0.0f) piercing++;
    }
    check("half_horizontal_pierces", piercing == samples / 2);

    /* fixed bend: projected onto the tangent plane it has no normal component */
    Vec2 pb = {0};
    check("project_ok", project_to_tangent(downhill, n, &pb) == 0);
    check("projected_on_tangent", fabsf(pb.x * n.x + pb.y * n.y) < 1e-6f);
    float pl = sqrtf(pb.x * pb.x + pb.y * pb.y);
    check("projected_along_tangent",
          fabsf(pb.x / pl - t.x) < 1e-6f && fabsf(pb.y / pl - t.y) < 1e-6f);
    check("project_normal_parallel_rejected",
          project_to_tangent(n, n, &pb) == -3);

    /* deviation 3: lighting -- vertical pseudo-normal vs slope normal */
    float light_dev = 0.0f;
    angle_between(up, n, &light_dev);
    check("light_deviation_30", fabsf(light_dev - 30.0f) < 1e-4f);

    /* normal blend band: no jump where flat ground meets the slope */
    const float spacing = 0.05f;                 /* 400 blades/m2 -> 1/sqrt(400) */
    const float max_lean = 5.0f * M_PI / 180.0f; /* tolerable lean step */
    float W = 0.0f;
    check("width_ok", smoothing_width(theta, spacing, max_lean, &W) == 0);
    check("width_value", fabsf(W - 0.30f) < 1e-5f);
    check("width_bad_spacing", smoothing_width(theta, 0.0f, max_lean, &W) == -3);
    check("width_bad_lean", smoothing_width(theta, spacing, 0.0f, &W) == -4);

    Vec2 bn = {0};
    blended_normal(0.0f, 0.0f, W, theta, &bn);
    check("blend_starts_vertical", bn.x == 0.0f && bn.y == 1.0f);
    blended_normal(W, 0.0f, W, theta, &bn);
    check("blend_ends_full_normal",
          fabsf(bn.x - n.x) < 1e-6f && fabsf(bn.y - n.y) < 1e-6f);
    blended_normal(W * 0.5f, 0.0f, W, theta, &bn);
    check("blend_midpoint_15deg", fabsf(bn.x + sinf(theta * 0.5f)) < 1e-6f
                                  && fabsf(bn.y - cosf(theta * 0.5f)) < 1e-6f);

    /* every blade-to-blade step inside the band stays within the lean budget */
    int step_ok = 1;
    Vec2 prev = {0.0f, 1.0f};
    for (float x = spacing; x <= W + 1e-6f; x += spacing) {
        Vec2 cur = {0};
        blended_normal(x, 0.0f, W, theta, &cur);
        float step = 0.0f;
        angle_between(prev, cur, &step);
        if (step > 5.0f + 1e-4f) step_ok = 0;
        prev = cur;
    }
    check("blend_lean_step_within_budget", step_ok);

    blended_normal(W * 3.0f, 0.0f, W, theta, &bn);
    check("blend_settles_past_band",
          fabsf(bn.x - n.x) < 1e-6f && fabsf(bn.y - n.y) < 1e-6f);

    /* density: real area / projected area = sec theta */
    float k = 0.0f;
    check("factor_ok", density_factor(theta, &k) == 0);
    check("factor_value", fabsf(k - 1.1547005f) < 1e-6f);
    float k0 = 0.0f;
    density_factor(0.0f, &k0);
    check("factor_flat_is_one", k0 == 1.0f);
    check("factor_bad_slope", density_factor(M_PI / 2.0f, &k) == -2);

    float gap = 0.0f;
    check("gap_ok", direction_only_gap(theta, &gap) == 0);
    check("gap_value", fabsf(gap - 0.1339746f) < 1e-6f);
    check("gap_flat_is_zero", direction_only_gap(0.0f, &gap) == 0 && gap == 0.0f);

    /* recompute: the flat-ground check above overwrote gap */
    direction_only_gap(theta, &gap);

    /* numeric report */
    printf("--- slope report (theta=30deg) ---\n");
    printf("root_axis_deviation_deg=%.4f\n", root_dev);
    printf("bend_plane_deviation_deg=%.4f\n", bend_dev);
    printf("lighting_normal_deviation_deg=%.4f\n", light_dev);
    printf("smoothing_width_m=%.4f\n", W);
    printf("density_factor_sec_theta=%.4f\n", k);
    printf("direction_only_density_gap=%.4f (%.2f%% below flat)\n",
           gap, gap * 100.0f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
