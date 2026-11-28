
/* recover: trampled grass, one expression drives both rest period and regrown height.

   A block of ground is described by its soil (root depth d) and the stomp count n
   it has taken.  The rest period is a power law in n whose exponent falls with root
   depth; the regrown height falls with the rest period.  Both outputs come out of
   the same expression, so taller soil recovers later but also stays shorter.

       p(d)  = Z0 / (Z0 + d)        power, 2/3 in sand, 0.4 in clay
       T(n,d)= T1 * n^p(d)          seconds without grass
       h(t)  = H_MAX * TAU / (TAU + t)   regrown height, short if t (the rest) is long

   The block size is what a road edge can be cut at: the sharpest height step the
   eye tolerates is U_ALLOW, and the worst step is between the two soils at their
   worst load.

       dH    = |h(T(n,d_clay)) - h(T(n,d_sand))|
       L_min = sqrt(2) * dH / U_ALLOW     (diagonal of the square block)              */
#include <stdio.h>
#include <math.h>

typedef struct {
    float z0;       /* root depth scale, m: shallower roots bend the power down more */
    float t1;       /* rest for a single stomp, s */
    float h_max;    /* height of grass that was never trampled, m */
    float tau_h;    /* rest at which regrown height is halved, s */
    float u_allow;  /* largest height step a road edge may show, m */
    float d_sand;
    float d_clay;
} Soil;

static int soil_valid(const Soil* s) {
    if (!s) return -1;
    if (!(s->z0 > 0.0f) || !(s->t1 > 0.0f) || !(s->h_max > 0.0f) ||
        !(s->tau_h > 0.0f) || !(s->u_allow > 0.0f)) return -2;
    if (!(s->d_sand >= 0.0f) || !(s->d_clay >= 0.0f)) return -3;
    return 0;
}

/* power in the stomp count, set by root depth; sand recovers on a higher exponent */
static int root_power(const Soil* s, float depth, float* out) {
    if (!s || !out) return -1;
    if (soil_valid(s) != 0) return -2;
    if (depth < 0.0f) return -3;
    *out = s->z0 / (s->z0 + depth);
    return 0;
}

/* seconds the block stays bare after n stomps */
static int rest_period(const Soil* s, float depth, float stomps, float* out) {
    if (!s || !out) return -1;
    if (soil_valid(s) != 0) return -2;
    if (stomps < 0.0f) return -3;
    if (stomps == 0.0f) { *out = 0.0f; return 0; }
    float p = 0.0f;
    if (root_power(s, depth, &p) != 0) return -2;
    *out = s->t1 * powf(stomps, p);
    return 0;
}

/* height the grass reaches after sitting bare for rest seconds; long rests stay short */
static int regrown_height(const Soil* s, float rest, float* out) {
    if (!s || !out) return -1;
    if (soil_valid(s) != 0) return -2;
    if (rest < 0.0f) return -3;
    *out = s->h_max * s->tau_h / (s->tau_h + rest);
    return 0;
}

/* both outputs at once, from the soil and the load */
static int block_recovery(const Soil* s, float depth, float stomps, float* rest, float* height) {
    if (!s || !rest || !height) return -1;
    if (rest_period(s, depth, stomps, rest) != 0) return -2;
    if (regrown_height(s, *rest, height) != 0) return -2;
    return 0;
}

/* height gap between the two soils at a given load; squared so the sign does not
   depend on which soil is passed first */
static int height_step(const Soil* s, float stomps, float* out) {
    if (!s || !out) return -1;
    if (soil_valid(s) != 0) return -2;
    float rs = 0.0f, rc = 0.0f, hs = 0.0f, hc = 0.0f;
    if (block_recovery(s, s->d_sand, stomps, &rs, &hs) != 0) return -2;
    if (block_recovery(s, s->d_clay, stomps, &rc, &hc) != 0) return -2;
    *out = fabsf(hc - hs);
    return 0;
}

/* block edge such that the diagonal height step between soils stays under u_allow.
   blocks narrower than this read as a ragged edge rather than a road. */
static int block_side(const Soil* s, float stomps, float* out) {
    if (!s || !out) return -1;
    if (soil_valid(s) != 0) return -2;
    float dh = 0.0f;
    if (height_step(s, stomps, &dh) != 0) return -2;
    *out = sqrtf(2.0f) * dh / s->u_allow;
    return 0;
}

/* the load that pushes the two soils furthest apart, and the block needed there.
   golden-section search; the gap is unimodal in n. */
static int worst_block(const Soil* s, float* side_out, float* stomps_out) {
    if (!s) return -1;
    if (soil_valid(s) != 0) return -2;
    float lo = 1.0f, hi = 1.0e5f;
    const float inv_phi = 0.6180339887f;
    float a = hi - inv_phi * (hi - lo);
    float b = lo + inv_phi * (hi - lo);
    float fa = 0.0f, fb = 0.0f;
    height_step(s, a, &fa);
    height_step(s, b, &fb);
    for (int i = 0; i < 100; i++) {
        if (fa < fb) {
            lo = a;
            a = b;
            fa = fb;
            b = lo + inv_phi * (hi - lo);
            height_step(s, b, &fb);
        } else {
            hi = b;
            b = a;
            fb = fa;
            a = hi - inv_phi * (hi - lo);
            height_step(s, a, &fa);
        }
        if (hi - lo < 1.0e-4f) break;
    }
    float n = 0.5f * (lo + hi);
    if (stomps_out) *stomps_out = n;
    return block_side(s, n, side_out);
}

/* block period, rounded up to whole seconds, as a block would actually hold it */
static int block_period(const Soil* s, float depth, float stomps, int* out) {
    if (!s || !out) return -1;
    float t = 0.0f;
    if (rest_period(s, depth, stomps, &t) != 0) return -2;
    if (t > 2.0e9f) return -3;
    *out = (int)ceilf(t);
    return 0;
}

/* root depth recovered from a fitted power; slopes because p is hyperbolic in d */
static int depth_from_power(const Soil* s, float p, float* out) {
    if (!s || !out) return -1;
    if (soil_valid(s) != 0) return -2;
    if (!(p > 0.0f) || !(p <= 1.0f)) return -3;
    *out = s->z0 * (1.0f - p) / p;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}
static int near(float a, float b, float tol) {
    return fabsf(a - b) <= tol * fmaxf(1.0f, fabsf(b));
}

int main(void) {
    Soil s = { 0.1f, 30.0f, 0.4f, 200.0f, 0.25f, 0.05f, 0.15f };

    float ps = 0.0f, pc = 0.0f;
    check("power_sand", root_power(&s, s.d_sand, &ps) == 0 && near(ps, 2.0f / 3.0f, 1e-5f));
    check("power_clay", root_power(&s, s.d_clay, &pc) == 0 && near(pc, 0.4f, 1e-5f));
    check("power_deeper_lower", pc < ps);
    check("power_shallower_high", root_power(&s, 0.0f, &ps) == 0 && near(ps, 1.0f, 1e-6f));

    float ts = 0.0f, tc = 0.0f;
    check("rest_ok", rest_period(&s, s.d_sand, 10.0f, &ts) == 0);
    check("rest_sand_10", near(ts, 139.248f, 1e-4f));
    check("rest_clay_10", rest_period(&s, s.d_clay, 10.0f, &tc) == 0 && near(tc, 75.357f, 1e-4f));
    check("rest_sand_longer", tc < ts);
    check("rest_one", rest_period(&s, s.d_sand, 1.0f, &ts) == 0 && near(ts, 30.0f, 1e-6f));
    check("rest_zero", rest_period(&s, s.d_sand, 0.0f, &ts) == 0 && ts == 0.0f);

    float ts2 = 0.0f, ts10 = 0.0f;
    rest_period(&s, s.d_sand, 2.0f, &ts2);
    rest_period(&s, s.d_sand, 10.0f, &ts10);
    check("rest_power_law", near(ts10 / ts2, powf(5.0f, 2.0f / 3.0f), 1e-5f));

    float hs = 0.0f, hc = 0.0f;
    check("height_ok", regrown_height(&s, 0.0f, &hs) == 0 && near(hs, 0.4f, 1e-6f));
    check("height_shortens", regrown_height(&s, 100.0f, &hs) == 0 && near(hs, 0.4f * 2.0f / 3.0f, 1e-5f));

    float rs = 0.0f, rc = 0.0f;
    check("block_ok", block_recovery(&s, s.d_sand, 10.0f, &rs, &hs) == 0);
    check("block_height_sand_10", near(hs, 0.235816f, 1e-4f));
    block_recovery(&s, s.d_clay, 10.0f, &rc, &hc);
    check("block_height_clay_10", near(hc, 0.290532f, 1e-4f));
    check("clay_taller_after", hc > hs);
    check("same_expression_rest", regrown_height(&s, rs, &ps) == 0 && near(ps, hs, 1e-6f));

    float dh = 0.0f;
    check("step_ok", height_step(&s, 10.0f, &dh) == 0 && near(dh, 0.054716f, 1e-4f));
    check("step_symmetric", height_step(&s, 0.0f, &dh) == 0 && dh == 0.0f);

    float L = 0.0f;
    check("side_ok", block_side(&s, 10.0f, &L) == 0);
    check("side_value", near(L, 0.309523f, 1e-4f));
    check("side_min_positive", L > 0.0f);
    check("side_zero_load", block_side(&s, 1.0f, &L) == 0 && L == 0.0f);

    float Lw = 0.0f, nw = 0.0f;
    check("worst_ok", worst_block(&s, &Lw, &nw) == 0);
    check("worst_load", near(nw, 163.014f, 2e-3f));
    check("worst_side", near(Lw, 0.638874f, 1e-4f));
    check("worst_exceeds_ref", Lw > 0.309523f);

    int tb = 0;
    check("period_ceil", block_period(&s, s.d_sand, 10.0f, &tb) == 0 && tb == 140);
    check("period_ceil_clay", block_period(&s, s.d_clay, 10.0f, &tb) == 0 && tb == 76);

    float d = 0.0f;
    check("depth_ok", depth_from_power(&s, 2.0f / 3.0f, &d) == 0 && near(d, s.d_sand, 1e-6f));
    check("depth_clay", depth_from_power(&s, 0.4f, &d) == 0 && near(d, s.d_clay, 1e-6f));

    check("bad_null", root_power(NULL, 0.1f, &ps) == -1);
    check("bad_soil", root_power(&(Soil){0}, 0.1f, &ps) == -2);
    check("bad_depth", root_power(&s, -0.1f, &ps) == -3);
    check("bad_stomps", rest_period(&s, s.d_sand, -1.0f, &ts) == -3);
    check("bad_rest", regrown_height(&s, -1.0f, &hs) == -3);
    check("bad_power", depth_from_power(&s, 0.0f, &d) == -3);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
