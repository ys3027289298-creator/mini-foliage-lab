/* ground: grass / dirt / stone blending from slope, noise and nearby stones,
   baked down to one RGB mix map so the shader pays one texture fetch, not four. */
#include <stdio.h>
#include <math.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* every tunable lives here so the bake and the shader sign-off agree */
typedef struct {
    float slope_lo;        /* cos(slope) where soil is still fully held */
    float slope_hi;        /* cos(slope) where no soil is held at all */
    float noise_patch;     /* slow octave cell, metres: the patch size */
    float noise_detail;    /* quick octave cell, metres: the crumbling edge */
    float noise_detail_amp;/* quick octave's share of the mix */
    float stone_radius;    /* stone footprint radius, metres */
    float stone_reach;     /* falloff distance beyond the footprint, metres */
    float stone_floor;     /* grass weight at a stone's edge */
    float stone_ceil;      /* grass weight once no stone is in reach */
    float floor_gain;      /* falloff steepness, in units of stone_reach */
    float min_grass;       /* floor at the stone weight's trough */
    float turf_baseline;   /* floor far from stones: the noise floor */
} GroundParams;

static void default_params(GroundParams* p) {
    p->slope_lo = 0.80f;         /* ~36.9 deg: soil holds below this */
    p->slope_hi = 0.50f;         /* ~60 deg: bare */
    p->noise_patch = 3.00f;      /* patch edges every 3 m */
    p->noise_detail = 0.45f;     /* crumble wavelength 0.9 m */
    p->noise_detail_amp = 0.35f;
    p->stone_radius = 2.00f;
    p->stone_reach = 1.50f;
    p->stone_floor = 0.05f;      /* a stone's edge: grass all but shut off */
    p->stone_ceil = 1.00f;       /* out of reach: no rock, grass fully allowed */
    p->floor_gain = 1.50f;
    p->min_grass = 0.04f;
    p->turf_baseline = 0.10f;    /* fills noise dips with sparse turf, not a lawn */
}

static float clamp01(float v) { return v < 0.0f ? 0.0f : (v > 1.0f ? 1.0f : v); }

/* --- weight 1: slope ---------------------------------------------------------
 * w_slope = clamp((n.y/|n| - slope_hi) / (slope_lo - slope_hi), 0, 1)
 * 1 on level ground, 0 on a cliff face.                                           */
static int slope_weight(const GroundParams* p, float nx, float ny, float nz, float* out) {
    if (!p || !out) return -1;
    float len = sqrtf(nx*nx + ny*ny + nz*nz);
    if (len < 1e-6f) return -2;
    *out = clamp01((ny / len - p->slope_hi) / (p->slope_lo - p->slope_hi));
    return 0;
}

/* --- weight 2: noise ---------------------------------------------------------
 * two octaves of value noise over the ground plane, tileable via a hashed grid.
 * w_noise = (1-a) * n(x/patch, z/patch) + a * n(x/detail, z/detail)              */
static float hash2(int ix, int iz) {
    uint32_t h = (uint32_t)ix * 374761393u + (uint32_t)iz * 668265263u;
    h = (h ^ (h >> 13)) * 1274126177u;
    h ^= h >> 16;
    return (float)(h & 0x00ffffffu) / (float)0x01000000u;
}

static float value_noise(float x, float z) {
    float fx = floorf(x), fz = floorf(z);
    int ix = (int)fx, iz = (int)fz;
    float tx = x - fx, tz = z - fz;
    tx = tx * tx * (3.0f - 2.0f * tx);
    tz = tz * tz * (3.0f - 2.0f * tz);
    float a = hash2(ix, iz),     b = hash2(ix + 1, iz);
    float c = hash2(ix, iz + 1), d = hash2(ix + 1, iz + 1);
    return a + (b - a) * tx + (c - a) * tz + (a - b - c + d) * tx * tz;
}

static int noise_weight(const GroundParams* p, float x, float z, float* out) {
    if (!p || !out) return -1;
    if (p->noise_patch <= 0.0f || p->noise_detail <= 0.0f) return -2;
    float a = clamp01(p->noise_detail_amp);
    float slow = value_noise(x / p->noise_patch, z / p->noise_patch);
    float fast = value_noise(x / p->noise_detail, z / p->noise_detail);
    *out = clamp01((1.0f - a) * slow + a * fast);
    return 0;
}

/* --- weight 3: stone distance ------------------------------------------------
 * d = max(0, min_i(|pos - stone_i|) - stone_radius)
 * w_stone = stone_ceil + (stone_floor - stone_ceil) * exp(-floor_gain * d / stone_reach)
 * and stone_ceil exactly once d >= stone_reach.                                   */
static float stone_distance(const GroundParams* p, float x, float z,
                            const float* sx, const float* sz, int n) {
    float best = p->stone_reach;
    if (!sx || !sz || n <= 0) return best;
    for (int i = 0; i < n; i++) {
        float dx = x - sx[i], dz = z - sz[i];
        float d = sqrtf(dx*dx + dz*dz) - p->stone_radius;
        if (d < 0.0f) d = 0.0f;
        if (d < best) best = d;
    }
    return best;
}

static int stone_weight(const GroundParams* p, float x, float z,
                        const float* sx, const float* sz, int n, float* out) {
    if (!p || !out) return -1;
    if (p->stone_radius < 0.0f || p->stone_reach <= 0.0f) return -2;
    float d = stone_distance(p, x, z, sx, sz, n);
    if (d >= p->stone_reach) { *out = p->stone_ceil; return 0; }
    float k = expf(-p->floor_gain * d / p->stone_reach);
    *out = p->stone_ceil + (p->stone_floor - p->stone_ceil) * k;
    return 0;
}

/* --- the minimum -------------------------------------------------------------
 * The raw product dies at any dip, so on gentle ground a noise trough leaves a
 * bald spot. The floor is tied to the stone weight: at the stone weight's trough
 * (a stone's edge) it is only min_grass, so stones stay bare; far from stones it
 * climbs to turf_baseline and fills the noise dips with sparse turf.
 * floor(w) = min_grass + (turf_baseline - min_grass) * clamp((w-stone_floor)/(stone_ceil-stone_floor), 0, 1) */
static float grass_floor(const GroundParams* p, float w_stone) {
    if (!p) return 0.0f;
    if (p->stone_ceil <= p->stone_floor) return p->turf_baseline;
    float t = clamp01((w_stone - p->stone_floor) / (p->stone_ceil - p->stone_floor));
    return p->min_grass + (p->turf_baseline - p->min_grass) * t;
}

/* --- all three weights -------------------------------------------------------
 * w_grass = w_slope * max(w_noise * w_stone, floor(w_stone))
 * The slope stays an outer gate: a cliff goes bare whatever the noise says,
 * while the floor only repairs dips in the noise/stone product.                  */
static int grass_weights(const GroundParams* p,
                         float nx, float ny, float nz, float x, float z,
                         const float* sx, const float* sz, int n,
                         float* w_slope, float* w_noise, float* w_stone,
                         float* w_grass, float* w_floor) {
    if (!p) return -1;
    float ws = 0.0f, wn = 0.0f, wg = 0.0f;
    if (slope_weight(p, nx, ny, nz, &ws) != 0) return -1;
    if (noise_weight(p, x, z, &wn) != 0) return -2;
    if (stone_weight(p, x, z, sx, sz, n, &wg) != 0) return -3;
    float raw = wn * wg;
    float fl = grass_floor(p, wg);
    if (w_slope) *w_slope = ws;
    if (w_noise) *w_noise = wn;
    if (w_stone) *w_stone = wg;
    if (w_floor) *w_floor = fl;
    if (w_grass) *w_grass = ws * (raw > fl ? raw : fl);
    return 0;
}

/* --- the material mix --------------------------------------------------------
 * g      = w_grass  (slope already folded in at shade time)
 * share  = 1 - w_stone  (how much of the non-grass area is rock, not soil)
 * grass  = g
 * stone  = (1 - g) * share
 * dirt   = 1 - grass - stone                                                        */
typedef struct { float grass, dirt, stone; } Mix;

static Mix blend_materials(float w_grass, float w_stone) {
    Mix m;
    float g = clamp01(w_grass);
    float share = clamp01(1.0f - w_stone);
    m.grass = g;
    m.stone = (1.0f - g) * share;
    m.dirt  = 1.0f - m.grass - m.stone;
    return m;
}

/* --- bake resolution ---------------------------------------------------------
 * One texel carries one mix, so the map cannot record anything narrower than a
 * texel. The quick octave is the finest structure that should survive; it needs
 * at least 3 texels per cycle (its period is 2*noise_detail):
 *   texel <= 2 * noise_detail / 3 = 0.30 m
 * We bake at 0.25 m/texel (4 texels/m, e.g. 512^2 covers 128 m), which gives the
 * 0.9 m octave 3.6 texels and keeps the texel power-of-two friendly.
 * Smallest bald spot: one texel (0.25 m) is a speck that bilinear filtering
 * averages away, so a patch needs 2x2 texels = 0.5 m to exist at all, and ~4x4
 * texels = 1.0 m to read as a bald spot rather than dithering.                     */
static int bake_resolution(const GroundParams* p, float* texel_m, float* smallest_m, float* reliable_m) {
    if (!p || !texel_m || !smallest_m || !reliable_m) return -1;
    if (p->noise_detail <= 0.0f) return -2;
    float max_texel = 2.0f * p->noise_detail / 3.0f;
    float texel = 0.25f;
    if (texel > max_texel) return -3;   /* chosen texel is too coarse for the detail octave */
    *texel_m = texel;
    *smallest_m = 2.0f * texel;         /* 2x2 texels */
    *reliable_m = 4.0f * texel;         /* 4x4 texels */
    return 0;
}

/* --- bake: R grass, G dirt, B stone, A stone coverage ------------------------
 * Baked with the ground flat (slope = 1); the shader folds in slope per pixel:
 *   g = R * slope;  dirt = G + R * (1 - slope);  stone = B
 * so the channels keep summing to 1 after the slope gate.                       */
static int bake_mix_map(const GroundParams* p, int width, int height,
                        const float* sx, const float* sz, int n,
                        uint8_t* rgba, float* texel_out) {
    if (!p || !rgba || width <= 0 || height <= 0) return -1;
    if (n > 0 && (!sx || !sz)) return -2;
    float texel = 0.0f, smallest = 0.0f, reliable = 0.0f;
    if (bake_resolution(p, &texel, &smallest, &reliable) != 0) return -3;
    if (texel_out) *texel_out = texel;
    for (int j = 0; j < height; j++) {
        for (int i = 0; i < width; i++) {
            float x = (i + 0.5f) * texel;
            float z = (j + 0.5f) * texel;
            float w_grass = 0.0f, w_stone = 0.0f;
            if (grass_weights(p, 0.0f, 1.0f, 0.0f, x, z, sx, sz, n,
                              NULL, NULL, &w_stone, &w_grass, NULL) != 0) return -4;
            Mix m = blend_materials(w_grass, w_stone);
            int o = (j * width + i) * 4;
            rgba[o + 0] = (uint8_t)(clamp01(m.grass) * 255.0f + 0.5f);
            rgba[o + 1] = (uint8_t)(clamp01(m.dirt)  * 255.0f + 0.5f);
            rgba[o + 2] = (uint8_t)(clamp01(m.stone) * 255.0f + 0.5f);
            rgba[o + 3] = (uint8_t)(clamp01(1.0f - w_stone) * 255.0f + 0.5f);
        }
    }
    return 0;
}

static int sample_mix_map(const uint8_t* rgba, int width, int i, int j, Mix* out) {
    if (!rgba || !out || width <= 0 || i < 0 || j < 0) return -1;
    int o = (j * width + i) * 4;
    out->grass = rgba[o + 0] / 255.0f;
    out->dirt  = rgba[o + 1] / 255.0f;
    out->stone = rgba[o + 2] / 255.0f;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    GroundParams p;
    default_params(&p);
    float ws = 0.0f, wn = 0.0f, wg = 0.0f, w_floor = 0.0f;

    /* --- slope ---------------------------------------------------------------- */
    check("slope_flat", slope_weight(&p, 0, 1, 0, &ws) == 0 && ws == 1.0f);
    check("slope_steep", slope_weight(&p, 0.9f, 0.1f, 0, &ws) == 0 && ws == 0.0f);
    {
        float nx = 0.70f, ny = 0.714f;   /* ~44.5 deg */
        slope_weight(&p, nx, ny, 0, &ws);
        float len = sqrtf(nx*nx + ny*ny);
        float expect = clamp01((ny/len - p.slope_hi) / (p.slope_lo - p.slope_hi));
        check("slope_fraction", fabsf(ws - expect) < 1e-5f);
        check("slope_fraction_between", ws > 0.0f && ws < 1.0f);
    }
    check("slope_normalised", slope_weight(&p, 0, 4, 0, &ws) == 0 && ws == 1.0f);

    /* --- noise ---------------------------------------------------------------- */
    check("noise_ok", noise_weight(&p, 3.2f, 7.1f, &wn) == 0);
    float n1 = 0.0f, n2 = 0.0f, n3 = 0.0f;
    noise_weight(&p, 3.2f, 7.1f, &n1);
    noise_weight(&p, 3.2f, 7.1f, &n2);
    noise_weight(&p, 9.7f, 2.4f, &n3);
    check("noise_deterministic", n1 == n2);
    check("noise_bounded", n1 >= 0.0f && n1 <= 1.0f);
    check("noise_varies", n1 != n3);
    /* the slow octave dominates: two texels inside one patch stay close */
    float q1 = 0.0f, q2 = 0.0f;
    noise_weight(&p, 0.10f, 0.10f, &q1);
    noise_weight(&p, 0.35f, 0.10f, &q2);
    check("noise_locally_smooth", fabsf(q1 - q2) < 0.25f);
    check("noise_scale_positive", p.noise_patch > p.noise_detail);

    /* --- stones ---------------------------------------------------------------- */
    float sx[1] = { 10.0f }, sz[1] = { 10.0f };
    check("stone_under_floor",
          stone_weight(&p, 10.0f, 10.0f, sx, sz, 1, &wg) == 0 &&
          fabsf(wg - p.stone_floor) < 1e-5f);
    check("stone_far_ceiling",
          stone_weight(&p, 0.0f, 0.0f, sx, sz, 1, &wg) == 0 &&
          fabsf(wg - p.stone_ceil) < 1e-5f);
    check("stone_exactly_reach_is_ceil",
          stone_weight(&p, 10.0f + p.stone_radius + p.stone_reach, 10.0f, sx, sz, 1, &wg) == 0 &&
          fabsf(wg - p.stone_ceil) < 1e-6f);
    {
        float a = 0.0f, b = 0.0f, c = 0.0f;
        stone_weight(&p, 12.2f, 10.0f, sx, sz, 1, &a);
        stone_weight(&p, 13.0f, 10.0f, sx, sz, 1, &b);
        stone_weight(&p, 14.0f, 10.0f, sx, sz, 1, &c);
        check("stone_monotone", a < b && b < c);
        check("stone_between_floor_ceil",
              a >= p.stone_floor && c <= p.stone_ceil && a <= p.stone_ceil && c >= p.stone_floor);
    }

    /* --- the floor: low at the stone trough, high away from stones -------------- */
    check("floor_at_trough", fabsf(grass_floor(&p, p.stone_floor) - p.min_grass) < 1e-6f);
    check("floor_far_stones", fabsf(grass_floor(&p, p.stone_ceil) - p.turf_baseline) < 1e-6f);
    check("floor_rises_with_distance", grass_floor(&p, 0.10f) < grass_floor(&p, 0.25f));
    check("floor_below_one", grass_floor(&p, p.stone_ceil) < 1.0f);
    check("floor_min_small", p.min_grass < p.stone_floor);

    /* --- product + floor on a gentle slope with a noise trough ------------------ */
    {
        float ws_gentle = 0.0f;
        slope_weight(&p, 0.35f, 0.94f, 0, &ws_gentle);   /* ~20 deg */
        /* moot noise / stone product, as at a noise low on open ground */
        float raw = 0.05f * p.stone_ceil;
        float fl = grass_floor(&p, p.stone_ceil);
        check("dip_raw_below_floor", raw < fl);
        check("dip_lifted", ws_gentle * fl > ws_gentle * raw);
        check("dip_still_grass", ws_gentle * fl > 0.0f);
    }
    /* a cliff stays bare even where the floor is at its highest */
    {
        float cliff = 0.0f;
        grass_weights(&p, 0.95f, 0.05f, 0, 40.0f, 40.0f, NULL, NULL, 0,
                      &ws, &wn, &wg, &cliff, &w_floor);
        check("cliff_bare", cliff == 0.0f);
    }
    /* on a flat field far from stones the grass weight is at least the floor */
    {
        float g = 0.0f, fl = 0.0f;
        grass_weights(&p, 0, 1, 0, 40.0f, 40.0f, NULL, NULL, 0,
                      NULL, NULL, NULL, &g, &fl);
        check("flat_grass_ge_floor", g + 1e-6f >= fl);
        check("flat_grass_le_one", g <= 1.0f);
        check("flat_grass_positive", g > 0.0f);
    }
    /* right at a stone, the floor is low and the grass weight stays low */
    {
        float g = 0.0f;
        grass_weights(&p, 0, 1, 0, 10.0f, 10.0f, sx, sz, 1, NULL, NULL, NULL, &g, NULL);
        check("grass_at_stone_low", g < p.stone_floor + 1e-6f);
    }

    /* --- material mix ----------------------------------------------------------- */
    Mix m = blend_materials(0.4f, p.stone_ceil);
    check("blend_sums", fabsf(m.grass + m.dirt + m.stone - 1.0f) < 1e-6f);
    check("blend_has_soil", m.grass > 0.0f && m.dirt > 0.0f && m.stone >= 0.0f);
    Mix rock = blend_materials(0.0f, p.stone_floor);
    check("blend_stone_at_stone", rock.stone > 0.8f);
    Mix full = blend_materials(1.0f, p.stone_ceil);
    check("blend_pure_grass", fabsf(full.grass - 1.0f) < 1e-6f && full.dirt == 0.0f);

    /* --- bake resolution -------------------------------------------------------- */
    float texel = 0.0f, smallest = 0.0f, reliable = 0.0f;
    check("bake_res_ok", bake_resolution(&p, &texel, &smallest, &reliable) == 0);
    check("bake_texel_quarter", fabsf(texel - 0.25f) < 1e-6f);
    check("bake_smallest_half", fabsf(smallest - 0.50f) < 1e-6f);
    check("bake_reliable_one", fabsf(reliable - 1.00f) < 1e-6f);
    check("bake_3_samples_quick_octave", 2.0f * p.noise_detail / texel >= 3.0f);

    /* --- bake a small map and read it back ------------------------------------- */
    enum { W = 8, H = 8 };
    static uint8_t map[W * H * 4];
    float baked_texel = 0.0f;
    check("bake_ok", bake_mix_map(&p, W, H, NULL, NULL, 0, map, &baked_texel) == 0);
    check("bake_texel_out", fabsf(baked_texel - texel) < 1e-6f);
    {
        int bad_sum = 0, below_floor = 0;
        for (int j = 0; j < H; j++) {
            for (int i = 0; i < W; i++) {
                Mix s = {0};
                if (sample_mix_map(map, W, i, j, &s) != 0) { bad_sum = 1; continue; }
                if (fabsf(s.grass + s.dirt + s.stone - 1.0f) > 2.0f / 255.0f) bad_sum = 1;
                if (s.grass < p.turf_baseline - 1.0f / 255.0f) below_floor = 1;
            }
        }
        check("bake_channels_sum", !bad_sum);
        check("bake_floor_folded_in", !below_floor);
    }
    {
        Mix a = {0}, b = {0}, c = {0};
        sample_mix_map(map, W, 0, 0, &a);
        sample_mix_map(map, W, 3, 5, &b);
        sample_mix_map(map, W, 6, 6, &c);
        check("bake_not_flat", a.grass != b.grass || a.grass != c.grass || b.grass != c.grass);
    }
    /* stones in the bake: the texel under a stone is mostly rock */
    {
        static uint8_t rocky[W * H * 4];
        float stone_xs[1] = { W * texel * 0.5f }, stone_zs[1] = { H * texel * 0.5f };
        check("bake_with_stone_ok",
              bake_mix_map(&p, W, H, stone_xs, stone_zs, 1, rocky, NULL) == 0);
        Mix under = {0};
        sample_mix_map(rocky, W, W/2, H/2, &under);
        check("bake_under_stone_rocky", under.grass < 0.1f && under.stone > under.dirt);
    }

    /* --- error paths ------------------------------------------------------------ */
    check("bad_slope_zero_normal", slope_weight(&p, 0, 0, 0, &ws) == -2);
    check("bad_noise_scale", (p.noise_patch = 0.0f, noise_weight(&p, 0, 0, &wn)) == -2);
    default_params(&p);
    check("bad_stone_scale", (p.stone_reach = 0.0f, stone_weight(&p, 0, 0, NULL, NULL, 0, &wg)) == -2);
    default_params(&p);
    check("bad_bake_dims", bake_mix_map(&p, 0, 4, NULL, NULL, 0, map, &texel) == -1);
    check("bad_bake_stones", bake_mix_map(&p, W, H, NULL, NULL, 1, map, &texel) == -2);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
