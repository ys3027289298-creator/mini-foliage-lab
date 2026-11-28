/* snowmelt: snow cover from depth and aspect, and melt-map resolution. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* remaining-depth band over which a cell goes from bare ground to full snow,
   metres; this sets the areal coverage ramp inside one cell */
#define COVER_BAND 0.03f

typedef struct { unsigned char r, g, b; } Color;

static const Color SNOW_COLOR       = { 236, 240, 245 };
static const Color DEAD_GRASS_COLOR = { 122, 110, 70 };

static float deg2rad(float d) { return d * M_PI / 180.0f; }

/* southness of an aspect: 0 due north, 0.5 east/west, 1 due south */
static int southness(float aspect_deg, float* out) {
    if (!out) return -1;
    if (!(aspect_deg >= 0.0f && aspect_deg <= 360.0f)) return -2;
    *out = 0.5f * (1.0f - cosf(deg2rad(aspect_deg)));
    return 0;
}

/* relative melt rate: north 0.5, east/west 1.0, south 1.5 */
static int aspect_melt(float aspect_deg, float* out) {
    if (!out) return -1;
    float s = 0.0f;
    if (southness(aspect_deg, &s) != 0) return -2;
    *out = 0.5f + s;
    return 0;
}

/* snow cover in [0,1] at a point.
   melt is the depth melted on level ground; aspect scales it. thick snow
   keeps more depth after the same melt, so its cover stays high. */
static int snow_cover(float depth, float aspect_deg, float melt, float* out) {
    if (!out) return -1;
    if (!(depth >= 0.0f) || !(melt >= 0.0f)) return -2;
    float am = 0.0f;
    if (aspect_melt(aspect_deg, &am) != 0) return -3;
    float c = (depth - melt * am) / COVER_BAND;
    if (c < 0.0f) c = 0.0f;
    if (c > 1.0f) c = 1.0f;
    *out = c;
    return 0;
}

/* per-cell cover over a grid; depth and aspect are row-major arrays */
static int melt_map_build(int width, int height, const float* depth,
                          const float* aspect, float melt, float* cover) {
    if (width <= 0 || height <= 0) return -1;
    if (!depth || !aspect || !cover) return -1;
    if (!(melt >= 0.0f)) return -2;
    for (int i = 0; i < width * height; i++) {
        if (snow_cover(depth[i], aspect[i], melt, &cover[i]) != 0) return -3;
    }
    return 0;
}

/* classify one sample: 1 snow, 0 dead grass. no fraction, no blend. */
static int classify_cover(float cover, float threshold, int* is_snow) {
    if (!is_snow) return -1;
    if (!(cover >= 0.0f && cover <= 1.0f)) return -2;
    if (!(threshold >= 0.0f && threshold <= 1.0f)) return -3;
    *is_snow = cover >= threshold ? 1 : 0;
    return 0;
}

static int surface_color(int is_snow, Color* out) {
    if (!out) return -1;
    if (is_snow != 0 && is_snow != 1) return -2;
    *out = is_snow ? SNOW_COLOR : DEAD_GRASS_COLOR;
    return 0;
}

/* every cell becomes exactly one of the two surface colours */
static int melt_map_render(const float* cover, int n, float threshold, Color* out) {
    if (!cover || !out || n <= 0) return -1;
    for (int i = 0; i < n; i++) {
        int is_snow = 0;
        if (classify_cover(cover[i], threshold, &is_snow) != 0) return -2;
        if (surface_color(is_snow, &out[i]) != 0) return -3;
    }
    return 0;
}

/* horizontal width of the melt edge on a slope. depth rises by tan(slope)
   per horizontal metre, so the COVER_BAND of depth that spans partial
   cover spans COVER_BAND / tan(slope) metres across the ground. */
static int edge_width(float slope_deg, float* out) {
    if (!out) return -1;
    if (!(slope_deg > 0.0f && slope_deg < 90.0f)) return -2;
    *out = COVER_BAND / tanf(deg2rad(slope_deg));
    return 0;
}

/* largest cell that keeps the boundary within max_error of the edge width */
static int melt_map_cell_size(float slope_deg, float max_error, float* out) {
    if (!out) return -1;
    if (!(max_error > 0.0f && max_error <= 1.0f)) return -2;
    float w = 0.0f;
    if (edge_width(slope_deg, &w) != 0) return -3;
    *out = w * max_error;
    return 0;
}

/* fraction of the edge width that one cell can misplace the boundary */
static int resolution_error(float edge_w, float cell, float* out) {
    if (!out) return -1;
    if (!(edge_w > 0.0f) || !(cell > 0.0f)) return -2;
    *out = cell / edge_w;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

static int color_eq(const Color* a, const Color* b) {
    return a->r == b->r && a->g == b->g && a->b == b->b;
}

int main(void) {
    float s = 0.0f;

    check("south_is_1", southness(180.0f, &s) == 0 && fabsf(s - 1.0f) < 1e-5f);
    check("north_is_0", southness(0.0f, &s) == 0 && s == 0.0f);
    check("east_is_half", southness(90.0f, &s) == 0 && fabsf(s - 0.5f) < 1e-5f);
    check("west_is_half", southness(270.0f, &s) == 0 && fabsf(s - 0.5f) < 1e-5f);
    check("aspect_360_ok", southness(360.0f, &s) == 0 && s < 1e-5f);
    check("bad_aspect", southness(-1.0f, &s) == -2);
    check("bad_aspect_high", southness(361.0f, &s) == -2);

    float melt_s = 0.0f, melt_e = 0.0f, melt_n = 0.0f;
    aspect_melt(180.0f, &melt_s);
    aspect_melt(90.0f, &melt_e);
    aspect_melt(0.0f, &melt_n);
    check("south_melts_fastest", melt_s > melt_e && melt_e > melt_n);
    check("melt_values", fabsf(melt_s - 1.5f) < 1e-5f &&
                         fabsf(melt_e - 1.0f) < 1e-5f &&
                         fabsf(melt_n - 0.5f) < 1e-5f);
    check("bad_melt_aspect", aspect_melt(-1.0f, &melt_s) == -2);

    float thin = 0.0f, thick = 0.0f;
    check("cover_ok", snow_cover(0.06f, 180.0f, 0.03f, &thin) == 0);
    check("cover_in_range", thin >= 0.0f && thin <= 1.0f);
    check("cover_value", fabsf(thin - 0.5f) < 1e-5f);
    snow_cover(0.07f, 180.0f, 0.03f, &thick);
    check("thicker_melts_slower", thick > thin);

    float south_c = 0.0f, north_c = 0.0f;
    snow_cover(0.06f, 180.0f, 0.03f, &south_c);
    snow_cover(0.06f, 0.0f, 0.03f, &north_c);
    check("south_cover_less", south_c < north_c);
    check("fully_melted", snow_cover(0.02f, 180.0f, 0.1f, &s) == 0 && s == 0.0f);
    check("deep_full_cover", snow_cover(0.5f, 0.0f, 0.01f, &s) == 0 && s == 1.0f);
    check("bare_ground", snow_cover(0.0f, 180.0f, 0.0f, &s) == 0 && s == 0.0f);
    check("bad_depth", snow_cover(-0.01f, 180.0f, 0.03f, &s) == -2);
    check("bad_melt", snow_cover(0.06f, 180.0f, -1.0f, &s) == -2);
    check("bad_cover_aspect", snow_cover(0.06f, 400.0f, 0.03f, &s) == -3);

    int is_snow = -1;
    check("class_snow", classify_cover(0.8f, 0.5f, &is_snow) == 0 && is_snow == 1);
    check("class_grass", classify_cover(0.2f, 0.5f, &is_snow) == 0 && is_snow == 0);
    check("class_at_threshold", classify_cover(0.5f, 0.5f, &is_snow) == 0 && is_snow == 1);
    check("bad_class_cover", classify_cover(1.2f, 0.5f, &is_snow) == -2);
    check("bad_class_threshold", classify_cover(0.5f, -0.1f, &is_snow) == -3);

    Color c = { 0, 0, 0 };
    check("snow_color", surface_color(1, &c) == 0 && color_eq(&c, &SNOW_COLOR));
    check("grass_color", surface_color(0, &c) == 0 && color_eq(&c, &DEAD_GRASS_COLOR));
    check("colors_differ", !color_eq(&SNOW_COLOR, &DEAD_GRASS_COLOR));
    check("bad_surface", surface_color(2, &c) == -2);

    int blends = 0;
    for (int i = 0; i <= 20; i++) {
        Color col = { 0, 0, 0 };
        int is = 0;
        if (classify_cover(i / 20.0f, 0.5f, &is) != 0 ||
            surface_color(is, &col) != 0 ||
            (!color_eq(&col, &SNOW_COLOR) && !color_eq(&col, &DEAD_GRASS_COLOR))) {
            blends++;
        }
    }
    check("never_blended", blends == 0);

    float w45 = 0.0f, w20 = 0.0f, w35 = 0.0f;
    check("edge_ok", edge_width(45.0f, &w45) == 0);
    check("edge_45_is_band", fabsf(w45 - COVER_BAND) < 1e-6f);
    edge_width(20.0f, &w20);
    edge_width(35.0f, &w35);
    check("steeper_narrower", w35 < w20);
    check("bad_slope_zero", edge_width(0.0f, &w35) == -2);
    check("bad_slope_90", edge_width(90.0f, &w35) == -2);

    float cell = 0.0f, err = 0.0f;
    edge_width(20.0f, &w20);
    check("cell_ok", melt_map_cell_size(20.0f, 0.2f, &cell) == 0);
    check("cell_twenty_percent", fabsf(cell - 0.2f * w20) < 1e-7f);
    check("err_within_20pct", resolution_error(w20, cell, &err) == 0 && err <= 0.2f + 1e-6f);

    float finer = 0.0f;
    melt_map_cell_size(20.0f, 0.1f, &finer);
    float finer_err = 0.0f;
    resolution_error(w20, finer, &finer_err);
    check("finer_smaller_error", finer < cell && finer_err < err);
    check("bad_max_error", melt_map_cell_size(20.0f, 0.0f, &cell) == -2);
    check("bad_max_error_high", melt_map_cell_size(20.0f, 1.5f, &cell) == -2);
    check("bad_error_inputs", resolution_error(0.0f, 1.0f, &err) == -2);

    enum { N = 40 };
    const float slope = 20.0f;
    const float max_error = 0.2f;
    const float melt = 0.04f;
    const float mult = 1.5f;
    float depth[N], aspect[N], cover[N];
    float g = tanf(deg2rad(slope));
    float base = melt * mult - COVER_BAND;   /* cover 0 at x = 0 */
    edge_width(slope, &w20);
    melt_map_cell_size(slope, max_error, &cell);
    for (int i = 0; i < N; i++) {
        depth[i] = base + g * ((i + 0.5f) * cell);
        aspect[i] = 180.0f;
    }
    check("map_build", melt_map_build(N, 1, depth, aspect, melt, cover) == 0);

    int cover_ok = 1;
    for (int i = 0; i < N; i++) {
        if (!(cover[i] >= 0.0f && cover[i] <= 1.0f)) cover_ok = 0;
    }
    check("map_cover_range", cover_ok);

    /* continuous cover crosses 0.5 at depth = melt*mult + half band */
    float x_half = (melt * mult + 0.5f * COVER_BAND - base) / g;
    int first_snow = -1;
    for (int i = 0; i < N; i++) {
        int is = 0;
        classify_cover(cover[i], 0.5f, &is);
        if (is) { first_snow = i; break; }
    }
    check("map_has_edge", first_snow > 0 && first_snow < N);
    float x_map = first_snow * cell;   /* midpoint between the two cell centres */
    check("map_edge_within_20pct", fabsf(x_map - x_half) <= max_error * w20 + 1e-6f);

    int partial = 0;
    for (int i = 0; i < N; i++) {
        if (cover[i] > 0.0f && cover[i] < 1.0f) partial++;
    }
    check("map_resolves_edge", partial >= 4 && partial <= 6);

    Color pixels[N];
    check("map_render", melt_map_render(cover, N, 0.5f, pixels) == 0);
    int snow_px = 0, grass_px = 0, other_px = 0;
    for (int i = 0; i < N; i++) {
        if (color_eq(&pixels[i], &SNOW_COLOR)) snow_px++;
        else if (color_eq(&pixels[i], &DEAD_GRASS_COLOR)) grass_px++;
        else other_px++;
    }
    check("render_binary", other_px == 0 && snow_px > 0 && grass_px > 0);
    check("render_no_blend", snow_px + grass_px == N);

    float d2[4] = { 0.06f, 0.06f, 0.06f, 0.06f };
    float a2[4] = { 180.0f, 0.0f, 90.0f, 270.0f };
    float c2[4];
    check("map_aspect", melt_map_build(4, 1, d2, a2, 0.04f, c2) == 0);
    check("map_aspect_split", c2[0] < c2[2] && c2[2] < c2[1] &&
                              fabsf(c2[2] - c2[3]) < 1e-6f);

    check("bad_map_width", melt_map_build(0, 1, depth, aspect, melt, cover) == -1);
    check("bad_map_null", melt_map_build(N, 1, NULL, aspect, melt, cover) == -1);
    check("bad_map_melt", melt_map_build(N, 1, depth, aspect, -1.0f, cover) == -2);
    check("bad_render", melt_map_render(cover, 0, 0.5f, pixels) == -1);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
