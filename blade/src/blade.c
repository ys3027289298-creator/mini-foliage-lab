
/* blade: grass blade bending under wind, with stiffness and height.

   Also the blade's leaf shape: the centreline is defined by a curvature
   profile kappa(s), not by a rectangle or a triangle. The shape fixes
   the normals, because the normal is the tangent turned by 90 degrees
   and the tangent is the integral of the curvature. */
#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846f
#endif

typedef struct {
    float height;
    float stiffness;   /* 0..1, higher is stiffer */
    float width;
} Blade;

/* horizontal displacement at the tip for a given wind force */
static int tip_deflection(const Blade* b, float wind, float* out) {
    if (!b || !out) return -1;
    if (b->height <= 0.0f) return -2;
    if (b->stiffness <= 0.0f) return -3;
    if (wind < 0.0f) return -4;
    /* deflection grows with the cube of height, inversely with stiffness */
    *out = wind * b->height * b->height * b->height / (3.0f * b->stiffness);
    return 0;
}

/* fraction of the blade that is bent, from the ground up */
static int bend_region(const Blade* b, float wind, float* out) {
    if (!b || !out) return -1;
    if (wind <= 0.0f) { *out = 0.0f; return 0; }
    float d = 0.0f;
    if (tip_deflection(b, wind, &d) != 0) return -2;
    float frac = d / (d + b->height);
    if (frac > 1.0f) frac = 1.0f;
    *out = frac;
    return 0;
}

/* phase offset so neighbouring blades do not bend in lockstep */
static float blade_phase(float x, float z, float wind_dir_x, float wind_dir_z, float wavelength) {
    if (wavelength <= 0.0f) return 0.0f;
    float along = x * wind_dir_x + z * wind_dir_z;
    return along / wavelength * 2.0f * M_PI;
}

/* ------------------------------------------------------------------ */
/* leaf shape                                                          */
/*                                                                     */
/* Curvature as a function of arc length s, near 0 at the root, peak at */
/* the middle, 0 at the tip:                                           */
/*                                                                     */
/*     kappa(s) = M * sin^2(pi * s / L)                                */
/*                                                                     */
/* M is the peak curvature in 1/m; a positive M bows the blade towards */
/* -x, a negative M towards +x. The profile is the first curvature that */
/* is flat at the tip (kappa and kappa' both vanish at s = L), which is */
/* what makes the tip straighten out instead of hooking over. It is    */
/* also flat at the root for the same reason: the blade leaves the     */
/* ground vertical, then eases into its heaviest bend.                 */
/* ------------------------------------------------------------------ */

typedef struct { float x, y; } Vec2;

typedef struct {
    float length;      /* L, arc length of the centreline */
    float peak_curv;   /* M, curvature at the middle, 1/m */
    float half_width;  /* half width at the base */
} BladeShape;

/* signed curvature at arc length s in [0, length] */
static float curvature_at(const BladeShape* b, float s) {
    float u = s / b->length;
    if (u < 0.0f) u = 0.0f;
    if (u > 1.0f) u = 1.0f;
    float sa = sinf((float)M_PI * u);
    return b->peak_curv * sa * sa;
}

/* tangent angle from the ground, in radians:
   theta(s) = integral_0^s kappa(u) du
            = M * (s/2 - L/(4*pi) * sin(2*pi*s/L))
   (substitute a = pi*u/L: (M L/pi) * integral_0^a sin^2 = (M L/pi) *
   (a/2 - sin(2a)/4)).
   theta(L) = M*L/2, theta(L/2) = M*L/4.
   The normal is the tangent turned by +90 degrees, so this is also the
   normal angle minus pi/2, and a positive kappa leans the blade to -x. */
static float tangent_angle(const BladeShape* b, float s) {
    float u = s / b->length;
    if (u < 0.0f) u = 0.0f;
    if (u > 1.0f) u = 1.0f;
    return b->peak_curv * (0.5f * s - b->length / (4.0f * (float)M_PI) *
                           sinf(2.0f * (float)M_PI * u));
}

/* centreline point at arc length s, root at the origin, tangent at the
   root pointing up (+y):
       x(s) = integral_0^s -sin(theta) du
       y(s) = integral_0^s  cos(theta) du
   Simpson on 64 equal nodes; the integrand is smooth, so the error is
   far below anything visible. */
static Vec2 centreline(const BladeShape* b, float s) {
    const int n = 64;
    if (s <= 0.0f) return (Vec2){ 0.0f, 0.0f };
    if (s > b->length) s = b->length;
    float h = s / (float)n;
    double sx = 0.0, sy = 0.0;
    for (int i = 0; i <= n; i++) {
        float th = tangent_angle(b, h * (float)i);
        double w = (i == 0 || i == n) ? 1.0 : (i & 1 ? 4.0 : 2.0);
        sx += -w * sin((double)th);
        sy +=  w * cos((double)th);
    }
    float f = (float)(h / 3.0);
    return (Vec2){ f * (float)sx, f * (float)sy };
}

/* unit tangent at arc length s; the bend angle is measured off +y, so a
   positive curvature leans the blade towards -x */
static Vec2 tangent_at(const BladeShape* b, float s) {
    float th = tangent_angle(b, s);
    return (Vec2){ -sinf(th), cosf(th) };
}

/* unit normal: the tangent turned counter-clockwise by 90 degrees.
   Rotating the curve turns its normal with it, so this is the normal of
   whatever curve the shape produces, not an approximation of it. */
static Vec2 normal_at(const BladeShape* b, float s) {
    Vec2 t = tangent_at(b, s);
    return (Vec2){ -t.y, t.x };
}

/* cubic Bezier segment of a shape whose end tangents are exact:
       A, A + (h/3) TA, B - (h/3) TB, B
   h is the arc length of the segment. The curve leaves A along TA and
   arrives at B along TB, so the normals at both ends are exact. */
typedef struct { Vec2 p0, p1, p2, p3; } CubicSegment;

static CubicSegment shaped_segment(const BladeShape* b, float s0, float s1) {
    Vec2 A = centreline(b, s0), B = centreline(b, s1);
    Vec2 TA = tangent_at(b, s0), TB = tangent_at(b, s1);
    float k = (s1 - s0) / 3.0f;
    return (CubicSegment){
        A,
        (Vec2){ A.x + k * TA.x, A.y + k * TA.y },
        (Vec2){ B.x - k * TB.x, B.y - k * TB.y },
        B
    };
}

static Vec2 cubic_point(CubicSegment c, float t) {
    float u = 1.0f - t;
    float a = u*u*u, bb = 3.0f*u*u*t, cc = 3.0f*u*t*t, d = t*t*t;
    return (Vec2){ a*c.p0.x + bb*c.p1.x + cc*c.p2.x + d*c.p3.x,
                   a*c.p0.y + bb*c.p1.y + cc*c.p2.y + d*c.p3.y };
}

/* normal of a cubic Bezier: turn B'(t), an exact quadratic, by 90 deg */
static Vec2 cubic_normal(CubicSegment c, float t) {
    float u = 1.0f - t;
    Vec2 d = { 3.0f*u*u*(c.p1.x-c.p0.x) + 6.0f*u*t*(c.p2.x-c.p1.x) + 3.0f*t*t*(c.p3.x-c.p2.x),
               3.0f*u*u*(c.p1.y-c.p0.y) + 6.0f*u*t*(c.p2.y-c.p1.y) + 3.0f*t*t*(c.p3.y-c.p2.y) };
    float len = sqrtf(d.x*d.x + d.y*d.y);
    if (len <= 1e-12f) return (Vec2){ 0.0f, 0.0f };
    return (Vec2){ -d.y / len, d.x / len };
}

/* the control points: root, curvature peak, tip.
   The peak sits at arc length L/2: the curvature profile is symmetric
   about the middle, so that is where the blade bows the most. Two cubic
   segments run through the three points, root -> peak -> tip, with
   handles derived from the exact end tangents. */
typedef struct {
    Vec2 P0, P1, P2;              /* root, peak, tip */
    CubicSegment seg[2];          /* derived tangent handles */
    Vec2 peak_normal, tip_normal;
    float peak_angle, tip_angle;  /* tangent angles, radians */
    float normal_gap_peak_tip;    /* angle between middle and tip normals */
    float max_normal_error;       /* max angle error, derived curve vs shape */
} BladePath;

/* M that makes the angle between the middle and tip normals equal psi.
   theta(L/2) = M*L/4 and theta(L) = M*L/2, so the gap between the middle
   normal and the tip normal is exactly M*L/4 (the root normal is the
   same as the tip normal, both with curvature zero):
       M = 4 * psi / L. */
static int peak_curv_for_gap(float length, float psi, float* out) {
    if (!out) return -1;
    if (length <= 0.0f) return -2;
    if (psi < 0.0f) return -3;
    *out = 4.0f * psi / length;
    return 0;
}

/* max angle between the derived cubic normals and the shape normals */
static float max_normal_error_rad(const BladeShape* b) {
    const int n = 128;
    float worst = 0.0f;
    float half = 0.5f * b->length;
    CubicSegment seg0 = shaped_segment(b, 0.0f, half);
    CubicSegment seg1 = shaped_segment(b, half, b->length);
    for (int i = 0; i <= n; i++) {
        float s = b->length * (float)i / (float)n;
        CubicSegment c = (s <= half) ? seg0 : seg1;
        float t = (s <= half) ? s / half : (s - half) / half;
        Vec2 nt = normal_at(b, s);
        Vec2 nc = cubic_normal(c, t);
        float err = atan2f(fabsf(nt.x * nc.y - nt.y * nc.x),
                           nt.x * nc.x + nt.y * nc.y);
        if (err > worst) worst = err;
    }
    return worst;
}

static int blade_path(const BladeShape* b, BladePath* out) {
    if (!b || !out) return -1;
    if (b->length <= 0.0f) return -2;
    if (b->peak_curv < 0.0f) return -3;

    float half = 0.5f * b->length;
    out->P0 = centreline(b, 0.0f);
    out->P1 = centreline(b, half);
    out->P2 = centreline(b, b->length);
    out->seg[0] = shaped_segment(b, 0.0f, half);
    out->seg[1] = shaped_segment(b, half, b->length);

    out->peak_normal = normal_at(b, half);
    out->tip_normal = normal_at(b, b->length);
    out->peak_angle = tangent_angle(b, half);
    out->tip_angle = tangent_angle(b, b->length);
    out->normal_gap_peak_tip = atan2f(fabsf(out->peak_normal.x * out->tip_normal.y -
                                            out->peak_normal.y * out->tip_normal.x),
                                      out->peak_normal.x * out->tip_normal.x +
                                      out->peak_normal.y * out->tip_normal.y);
    out->max_normal_error = max_normal_error_rad(b);
    return 0;
}

/* the blade outline: offset the centreline by half width both ways */
static int blade_outline(const BladeShape* b, float s, Vec2* left, Vec2* right) {
    if (!b || !left || !right) return -1;
    if (s < 0.0f || s > b->length) return -2;
    Vec2 c = centreline(b, s);
    Vec2 n = normal_at(b, s);
    left->x  = c.x + b->half_width * n.x;
    left->y  = c.y + b->half_width * n.y;
    right->x = c.x - b->half_width * n.x;
    right->y = c.y - b->half_width * n.y;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

/* print a diagnostic value with 3 decimals, prefixed so it cannot be
   mistaken for a pass/fail line */
static void show(const char* name, float v) {
    printf("diag_%s=%.3f\n", name, (double)v);
}

/* angle between two unit vectors, radians */
static float vec_angle(Vec2 a, Vec2 b) {
    return atan2f(fabsf(a.x * b.y - a.y * b.x), a.x * b.x + a.y * b.y);
}

int main(void) {
    Blade b = { 0.4f, 0.5f, 0.02f };
    float d = 0.0f;
    check("ok", tip_deflection(&b, 1.0f, &d) == 0);
    check("positive", d > 0.0f);
    check("zero_wind", tip_deflection(&b, 0.0f, &d) == 0 && d == 0.0f);

    /* recompute d: the zero-wind case above overwrote it */
    tip_deflection(&b, 1.0f, &d);
    float d2 = 0.0f;
    Blade stiff = { 0.4f, 1.0f, 0.02f };
    tip_deflection(&stiff, 1.0f, &d2);
    check("stiffer_less", d2 < d);

    float d3 = 0.0f;
    Blade tall = { 0.8f, 0.5f, 0.02f };
    tip_deflection(&tall, 1.0f, &d3);
    check("taller_more", d3 > d * 4.0f);

    float f = 0.0f;
    check("bend_ok", bend_region(&b, 1.0f, &f) == 0);
    check("bend_between", f > 0.0f && f < 1.0f);
    bend_region(&b, 0.0f, &f);
    check("bend_zero_wind", f == 0.0f);

    check("bad_height", tip_deflection(&(Blade){0.0f, 0.5f, 0.02f}, 1.0f, &d) == -2);
    check("bad_stiffness", tip_deflection(&(Blade){0.4f, 0.0f, 0.02f}, 1.0f, &d) == -3);
    check("bad_wind", tip_deflection(&b, -1.0f, &d) == -4);

    check("phase_zero_at_origin", fabsf(blade_phase(0, 0, 1, 0, 2.0f)) < 1e-5f);
    check("phase_one_wavelength",
          fabsf(blade_phase(2.0f, 0, 1, 0, 2.0f) - 2.0f * M_PI) < 1e-4f);

    /* ---- leaf shape ------------------------------------------------- */

    const float L = 0.30f;   /* m, one blade */
    const float M = 1.6f;    /* 1/m, peak curvature at the middle */
    BladeShape sh = { L, M, 0.010f };

    check("curv_root_zero", fabsf(curvature_at(&sh, 0.0f)) < 1e-7f);
    check("curv_tip_zero", fabsf(curvature_at(&sh, L)) < 1e-7f);
    check("curv_peak_mid", fabsf(curvature_at(&sh, 0.5f * L) - M) < 1e-5f);
    check("curv_root_gentle", fabsf(curvature_at(&sh, 0.10f * L)) < 0.2f * M);
    check("curv_mid_strong", fabsf(curvature_at(&sh, 0.45f * L)) > 0.95f * M);

    /* curvature is the arc-length derivative of the tangent angle */
    float deriv_err = 0.0f;
    for (int i = 1; i < 40; i++) {
        float s = L * (float)i / 40.0f;
        float h = L * 1e-3f;
        float numeric = (tangent_angle(&sh, s + h) - tangent_angle(&sh, s - h)) / (2.0f * h);
        float err = fabsf(numeric - curvature_at(&sh, s));
        if (err > deriv_err) deriv_err = err;
    }
    check("curv_is_dtheta_ds", deriv_err < 1e-2f);

    /* tangent and normal are unit length, perpendicular, and the normal
       is the tangent turned counter-clockwise */
    Vec2 t = tangent_at(&sh, 0.3f * L), n = normal_at(&sh, 0.3f * L);
    check("tangent_unit", fabsf(sqrtf(t.x*t.x + t.y*t.y) - 1.0f) < 1e-6f);
    check("normal_unit", fabsf(sqrtf(n.x*n.x + n.y*n.y) - 1.0f) < 1e-6f);
    check("normal_square", fabsf(t.x*n.x + t.y*n.y) < 1e-6f);
    check("normal_is_t_rot90", fabsf(n.x + t.y) < 1e-6f && fabsf(n.y - t.x) < 1e-6f);

    /* the blade leaves the ground with a horizontal normal (it points
       straight up) and bends to -x */
    Vec2 t0 = tangent_at(&sh, 0.0f);
    check("root_upright", fabsf(t0.x) < 1e-6f && fabsf(t0.y - 1.0f) < 1e-6f);
    Vec2 mid_pt = centreline(&sh, 0.5f * L);
    check("bows_left", mid_pt.x < 0.0f && mid_pt.y > 0.0f);

    /* total turn is M*L/2 */
    float tip_turn = vec_angle(t0, tangent_at(&sh, L));
    check("tip_turn_value", fabsf(tip_turn - 0.5f * M * L) < 1e-4f);
    check("tip_straighter_than_mid",
          fabsf(curvature_at(&sh, L)) < fabsf(curvature_at(&sh, 0.5f * L)));

    /* ---- curvature profile -> controls -> normals ------------------- */

    BladePath bp;
    check("path_ok", blade_path(&sh, &bp) == 0);

    /* the three controls sit on the centreline: root, peak, tip */
    check("control0_root", fabsf(bp.P0.x) < 1e-6f && fabsf(bp.P0.y) < 1e-6f);
    check("control1_bows", bp.P1.x < 0.0f && bp.P1.y > 0.0f);
    check("control2_tip", bp.P2.y > bp.P1.y && bp.P2.x < bp.P1.x);

    /* the derived cubic curve really passes through them */
    Vec2 c_mid = cubic_point(bp.seg[0], 1.0f);
    check("cubic_hits_peak",
          sqrtf((c_mid.x-bp.P1.x)*(c_mid.x-bp.P1.x) + (c_mid.y-bp.P1.y)*(c_mid.y-bp.P1.y)) < 1e-6f);
    Vec2 c_tip = cubic_point(bp.seg[1], 1.0f);
    check("cubic_hits_tip",
          sqrtf((c_tip.x-bp.P2.x)*(c_tip.x-bp.P2.x) + (c_tip.y-bp.P2.y)*(c_tip.y-bp.P2.y)) < 1e-6f);

    /* the three controls and the two derived handles, for M = 1.6 */
    show("P0_x", bp.P0.x); show("P0_y", bp.P0.y);
    show("P1_x", bp.P1.x); show("P1_y", bp.P1.y);
    show("P2_x", bp.P2.x); show("P2_y", bp.P2.y);
    show("handle1_x", bp.seg[0].p1.x); show("handle1_y", bp.seg[0].p1.y);
    show("handle2_x", bp.seg[0].p2.x); show("handle2_y", bp.seg[0].p2.y);
    show("gap_deg", bp.normal_gap_peak_tip * 180.0f / (float)M_PI);
    show("max_normal_err_deg", bp.max_normal_error * 180.0f / (float)M_PI);

    /* the path normals match the shape normals; "the shape decides the
       normal" in numbers: under two degrees everywhere */
    check("path_normals_match", bp.max_normal_error < 2.0f * (float)M_PI / 180.0f);

    /* the gap between middle and tip normals is exactly M*L/4 while the
       total turn stays under pi: half the root-to-tip turn */
    check("gap_formula", fabsf(bp.normal_gap_peak_tip - M * L / 4.0f) < 1e-4f);

    Vec2 root_n = normal_at(&sh, 0.0f);
    float turn_root_tip = vec_angle(root_n, bp.tip_normal);
    check("gap_half_total_turn",
          fabsf(bp.normal_gap_peak_tip - 0.5f * turn_root_tip) < 1e-6f);
    check("mid_quarter_of_turn",
          fabsf(vec_angle(root_n, bp.peak_normal) - 0.25f * M * L) < 1e-5f);
    /* the tip curvature is zero: it is locally straight, so the normal
       barely changes across the last slice */
    check("tip_locally_straight",
          vec_angle(bp.tip_normal, normal_at(&sh, 0.999f * L)) < 2e-3f);

    /* the profile keeps the middle the most curved and the root gentle,
       so the run of normals root -> middle -> tip is monotone for a
       moderate bend: 20 degrees between middle and tip normals */
    float M20 = 0.0f;
    peak_curv_for_gap(L, 20.0f * (float)M_PI / 180.0f, &M20);
    BladeShape b20 = { L, M20, 0.010f };
    BladePath p20;
    blade_path(&b20, &p20);
    Vec2 n_r = normal_at(&b20, 0.0f);
    float a_r_m = vec_angle(n_r, p20.peak_normal);
    float a_r_t = vec_angle(n_r, p20.tip_normal);
    check("normals_advance", a_r_m > 0.0f && a_r_t > a_r_m);
    check("mid_bends_most", fabsf(curvature_at(&b20, 0.5f*L)) >
                            fabsf(curvature_at(&b20, 0.25f*L)) &&
                            fabsf(curvature_at(&b20, 0.5f*L)) >
                            fabsf(curvature_at(&b20, 0.75f*L)));

    /* the profile can be driven to an extreme: M = 12 bends the blade
       back past horizontal, and the solver still reports it */
    float Mext = 0.0f;
    peak_curv_for_gap(L, 2.5f, &Mext);
    show("extreme_curv", Mext);
    show("extreme_tip_turn_deg", 0.5f * Mext * L * 180.0f / (float)M_PI);

    /* pick M from a wanted normal gap, then measure it back */
    float targets[] = { 5.0f, 20.0f, 45.0f };
    for (int i = 0; i < 3; i++) {
        float want = targets[i] * (float)M_PI / 180.0f;
        float Mk = 0.0f;
        char name[64];
        snprintf(name, sizeof name, "gap_solve_%d", (int)targets[i]);
        int ok = peak_curv_for_gap(L, want, &Mk) == 0;
        if (ok) {
            BladeShape bb = { L, Mk, 0.010f };
            BladePath bz;
            ok = blade_path(&bb, &bz) == 0 &&
                 fabsf(bz.normal_gap_peak_tip - want) < 2.0f * (float)M_PI / 180.0f;
        }
        check(name, ok);
    }

    /* ninety degrees between middle and tip normals */
    float psi90 = 0.5f * (float)M_PI;
    float M90 = 0.0f;
    check("gap_solve_90", peak_curv_for_gap(L, psi90, &M90) == 0);
    BladeShape b90 = { L, M90, 0.010f };
    BladePath p90;
    blade_path(&b90, &p90);
    check("gap_90_value", fabsf(p90.normal_gap_peak_tip - psi90) < 2.0f * (float)M_PI / 180.0f);

    /* ---- errors ----------------------------------------------------- */
    check("bad_shape", blade_path(NULL, &bp) == -1);
    check("bad_length", blade_path(&(BladeShape){0.0f, M, 0.01f}, &bp) == -2);
    check("bad_curv", blade_path(&(BladeShape){L, -1.0f, 0.01f}, &bp) == -3);
    check("bad_gap", peak_curv_for_gap(L, -0.5f, &M90) == -3);
    check("bad_gap_len", peak_curv_for_gap(0.0f, 0.5f, &M90) == -2);

    /* ---- outline ---------------------------------------------------- */
    Vec2 lf, rt;
    check("outline_ok", blade_outline(&sh, 0.25f * L, &lf, &rt) == 0);
    Vec2 o_mid = centreline(&sh, 0.25f * L);
    float wsum = sqrtf((lf.x-o_mid.x)*(lf.x-o_mid.x) + (lf.y-o_mid.y)*(lf.y-o_mid.y));
    check("outline_half_width", fabsf(wsum - sh.half_width) < 1e-5f);
    check("outline_two_sides",
          sqrtf((lf.x-rt.x)*(lf.x-rt.x) + (lf.y-rt.y)*(lf.y-rt.y)) > 1.9f*sh.half_width);
    check("outline_bad_s", blade_outline(&sh, L + 0.1f, &lf, &rt) == -2);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
