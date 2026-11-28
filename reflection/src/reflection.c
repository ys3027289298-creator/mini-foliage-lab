
/* reflection: water-side grass inside the reflection pass -- how many texels
   a blade gets, what resolution would be needed to keep it, and what stands
   in for it when that resolution is not paid.

   Scene constants are the ones the lab already uses:
     blade.c    h = 0.40 m, w = 0.02 m   (20:1, a slender vertical blade)
     density.c  rho = 400 blades per m^2  -> one blade cell every 5 cm
     camera     1.08 rad vertical FOV over 1080 lines -> 1.0 mrad per pixel

   Reference view for every number below: z = 50 m, the far half of the
   water.  Nothing here is distance-free -- see reflection_size_scales().

   Two ways a blade is said to be "under a texel", and they do not agree:

     a. blades merged.  A texel holds rho*t^2 blades; >= 1 when the texel is
        one grass cell (5 cm).  Needs N = z*fov*sqrt(rho).
     b. the blade itself.  Its short side (w, not h) must be >= 1 texel.
        Needs N = z*fov/w.  A 20:1 blade is 4.47x (sqrt(h/w)) stricter here
        than the area rule, so the width binds and the height is free.

   With (b) binding, 50 m needs N = 2700 -> 4096 in powers of two -- more
   than the 1080 map the water itself is drawn at.  That is the cost the
   stand-in avoids: a low-frequency grass-colour map at one texel per grass
   cell (N = 1080 here), lit by 3rd-order SH (16 coefficients per colour,
   48 for RGB), plus a crisp band along the waterline for the outline the
   low frequencies cannot hold.
*/
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

typedef struct {
    float height;         /* m */
    float width;          /* m */
} Blade;

typedef struct {
    float blades_per_m2;
    float fov_y;          /* rad */
    float lines;          /* vertical pixels of the camera */
} View;

typedef struct {
    Blade blade;
    View  view;
    float distance;       /* m, reference view */
    int   map_used;       /* reflection map actually bound, low res */
} Scene;

static const Scene kScene = {
    { 0.40f, 0.02f },
    { 400.0f, 1.08f, 1080.0f },
    50.0f,
    512
};

/* ---------------------------------------------------------------- basics */

static int pixel_angle(const View* v, float* out) {
    if (!v || !out) return -1;
    if (v->fov_y <= 0.0f || v->lines <= 0.0f) return -2;
    *out = v->fov_y / v->lines;
    return 0;
}

/* one texel of an N-wide map over that view, in metres -- this is the same
   z*fov/N the sampling side uses, without the small-angle error */
static int texel_size(float z, const View* v, int n, float* out) {
    if (!out || !v) return -1;
    if (z <= 0.0f || n <= 0 || v->fov_y <= 0.0f) return -2;
    *out = z * v->fov_y / (float)n;
    return 0;
}

/* ------------------------------------------------- blade, in the ref map */

/* blade size in texels: short side (width) first, then long side, then the
   area it really covers -- the three numbers the rule can be stated with */
static int blade_texels(const Scene* s, int n, float* t_short, float* t_long, float* t_area) {
    if (!s || !t_short || !t_long || !t_area) return -1;
    float t = 0.0f;
    if (texel_size(s->distance, &s->view, n, &t) != 0) return -2;
    *t_short = s->blade.width  / t;
    *t_long  = s->blade.height / t;
    *t_area  = *t_short * *t_long;
    return 0;
}

/* how many blades share one texel of that map -- "several into one", which
   is the fog starting point, is this passing 1 */
static int blades_per_texel(const Scene* s, int n, float* out) {
    if (!s || !out) return -1;
    float t = 0.0f;
    if (texel_size(s->distance, &s->view, n, &t) != 0) return -2;
    *out = s->view.blades_per_m2 * t * t;
    return 0;
}

/* distance past which the short side drops under one texel of an N map */
static int distance_under_one_texel(const Scene* s, int n, float* out) {
    if (!s || !out) return -1;
    if (n <= 0 || s->view.fov_y <= 0.0f) return -2;
    *out = (float)n * s->blade.width / s->view.fov_y;
    return 0;
}

/* ---------------------------------------------- what a map would need */

static int next_pow2(int n) {
    int p = 1;
    if (n <= 1) return 1;
    while (p < n) {
        if (p > (1 << 29)) return -1;
        p <<= 1;
    }
    return p;
}

/* N that keeps the blade's short side at one texel */
static int required_n_short(const Scene* s, float* out) {
    if (!s || !out) return -1;
    if (s->blade.width <= 0.0f || s->view.fov_y <= 0.0f) return -2;
    *out = s->distance * s->view.fov_y / s->blade.width;
    return 0;
}

/* N that keeps exactly one blade cell per texel (several-into-one boundary) */
static int required_n_density(const Scene* s, float* out) {
    if (!s || !out) return -1;
    if (s->view.blades_per_m2 <= 0.0f) return -2;
    *out = s->distance * s->view.fov_y * sqrtf(s->view.blades_per_m2);
    return 0;
}

/* N that keeps one texel of blade area (the loosest of the three) */
static int required_n_area(const Scene* s, float* out) {
    if (!s || !out) return -1;
    float a = s->blade.width * s->blade.height;
    if (a <= 0.0f) return -2;
    *out = s->distance * s->view.fov_y / sqrtf(a);
    return 0;
}

/* ------------------------------------------------------------- stand-in */

static int sh3_per_channel(void) { return 16; }  /* l = 0..3 */
static int sh3_rgb(void) { return 16 * 3; }

/* grass cell: texel of the low-frequency colour map */
static int grass_cell(const Scene* s, float* out) {
    if (!s || !out) return -1;
    if (s->view.blades_per_m2 <= 0.0f) return -2;
    *out = 1.0f / sqrtf(s->view.blades_per_m2);
    return 0;
}

/* the substitute map's size: one texel per cell */
static int substitute_texel(const Scene* s, float* out_texel) {
    if (!s || !out_texel) return -1;
    float cell = 0.0f;
    if (grass_cell(s, &cell) != 0) return -2;
    *out_texel = cell;
    return 0;
}

/* edge band: wide enough to hide one texel of the low-frequency map and to
   survive as a visible line -- at least one screen pixel */
static int edge_band(const Scene* s, int n_substitute,
                     float* metres, float* pixels) {
    if (!s || !metres || !pixels) return -1;
    float t = 0.0f, pa = 0.0f;
    if (texel_size(s->distance, &s->view, n_substitute, &t) != 0) return -2;
    if (pixel_angle(&s->view, &pa) != 0) return -3;
    float px = s->distance * pa;
    *metres = t > px ? t : px;
    *pixels = *metres / px;
    return 0;
}

/* --------------------------------------------------------------- checks */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    const Scene* s = &kScene;
    float pa = 0.0f;
    check("pixel_angle_ok", pixel_angle(&s->view, &pa) == 0);
    check("pixel_angle_1mrad", fabsf(pa - 0.001f) < 1e-7f);

    /* the premise: on screen the blade is under a pixel across */
    float scr_w = s->blade.width  / (s->distance * pa);
    float scr_h = s->blade.height / (s->distance * pa);
    check("screen_width_under_px", scr_w < 1.0f && fabsf(scr_w - 0.4f) < 1e-4f);
    check("screen_height_px", fabsf(scr_h - 8.0f) < 1e-3f);

    /* texel of the low-res map actually bound: 54 m / 512 = 10.5 cm */
    float t512 = 0.0f;
    check("texel512_ok", texel_size(s->distance, &s->view, 512, &t512) == 0);
    check("texel512_10cm", fabsf(t512 - 0.10547f) < 1e-4f);

    /* blade in that map: 0.19 x 3.79 texels, 0.72 texels of area */
    float ts = 0.0f, tl = 0.0f, ta = 0.0f;
    check("blade512_ok", blade_texels(s, 512, &ts, &tl, &ta) == 0);
    check("blade512_short", fabsf(ts - 0.1896f) < 1e-3f);
    check("blade512_long", fabsf(tl - 3.792f) < 1e-2f);
    check("blade512_under_one_texel", ta < 1.0f);

    /* several blades merged into each texel */
    float bpt = 0.0f;
    check("bpt512_ok", blades_per_texel(s, 512, &bpt) == 0);
    check("bpt512_several", bpt > 4.0f && bpt < 5.0f);

    /* the short side is what binds: 4.47x the area rule */
    float n_short = 0.0f, n_dens = 0.0f, n_area = 0.0f;
    check("req_short_ok", required_n_short(s, &n_short) == 0);
    check("req_short_2700", fabsf(n_short - 2700.0f) < 1e-2f);
    check("req_density_ok", required_n_density(s, &n_dens) == 0);
    check("req_density_1080", fabsf(n_dens - 1080.0f) < 1e-2f);
    check("req_area_ok", required_n_area(s, &n_area) == 0);
    check("req_area_604", fabsf(n_area - 603.7f) < 0.1f);
    check("short_binds", n_short > n_dens && n_dens > n_area);
    check("short_over_area_is_sqrt_aspect",
          fabsf(n_short / n_area - sqrtf(s->blade.height / s->blade.width)) < 1e-3f);

    check("next_pow2_2700", next_pow2((int)(n_short + 0.5f)) == 4096);
    check("next_pow2_1040", next_pow2(1040) == 2048);

    /* at the required 4096: 1.52 x 30.3 texels, 46 texels of area */
    float rs = 0.0f, rl = 0.0f, ra = 0.0f;
    check("blade4096_ok", blade_texels(s, 4096, &rs, &rl, &ra) == 0);
    check("blade4096_short", fabsf(rs - 1.517f) < 1e-2f);
    check("blade4096_long", fabsf(rl - 30.34f) < 1e-1f);
    check("blade4096_area", fabsf(ra - 46.0f) < 0.25f);

    /* where each map gives out */
    float dz512 = 0.0f, dz4096 = 0.0f;
    check("dz512_ok", distance_under_one_texel(s, 512, &dz512) == 0);
    check("dz512_under_10m", fabsf(dz512 - 9.48f) < 0.01f);
    check("dz4096_ok", distance_under_one_texel(s, 4096, &dz4096) == 0);
    check("dz4096_76m", fabsf(dz4096 - 75.85f) < 0.05f);
    /* the required map gives out exactly at the reference distance */
    float dz_req = 0.0f;
    check("dz_req_ok", distance_under_one_texel(s, (int)(n_short + 0.5f), &dz_req) == 0);
    check("dz_req_is_50m", fabsf(dz_req - s->distance) < 1e-2f);

    /* stand-in: one texel per 5 cm cell */
    float cell = 0.0f;
    check("grass_cell_ok", grass_cell(s, &cell) == 0);
    check("grass_cell_5cm", fabsf(cell - 0.05f) < 1e-5f);
    float sub = 0.0f;
    check("substitute_ok", substitute_texel(s, &sub) == 0 && sub == cell);
    check("sh3_per_channel_16", sh3_per_channel() == 16);
    check("sh3_rgb_48", sh3_rgb() == 48);

    /* edge band at the substitute map's resolution: one 5 cm texel, which
       is also one screen pixel at 50 m */
    float band = 0.0f, band_px = 0.0f;
    check("band_ok", edge_band(s, 1080, &band, &band_px) == 0);
    check("band_5cm", fabsf(band - 0.05f) < 1e-5f);
    check("band_one_pixel", fabsf(band_px - 1.0f) < 1e-5f);

    /* waterline at 2 m: the band shrinks with the pixel, to 2 mm */
    float near_band = 0.0f, near_px = 0.0f;
    check("band_near_ok", edge_band(&(Scene){ s->blade, s->view, 2.0f, 512 },
                                    1080, &near_band, &near_px) == 0);
    check("band_near_2mm", fabsf(near_band - 0.002f) < 1e-6f);

    /* size scales with distance: no fixed map holds the whole water */
    float far_short = 0.0f;
    check("size_scales_ok", required_n_short(&(Scene){ s->blade, s->view, 100.0f, 512 },
                                             &far_short) == 0);
    check("size_scales_x2", fabsf(far_short - 2.0f * n_short) < 1e-2f);

    /* degenerate */
    check("bad_fov", pixel_angle(&(View){400.0f, 0.0f, 1080.0f}, &pa) == -2);
    check("bad_lines", pixel_angle(&(View){400.0f, 1.08f, 0.0f}, &pa) == -2);
    check("bad_texel_z", texel_size(0.0f, &s->view, 512, &t512) == -2);
    check("bad_texel_n", texel_size(50.0f, &s->view, 0, &t512) == -2);
    check("bad_density", required_n_density(&(Scene){ s->blade, {0.0f, 1.08f, 1080.0f}, 50.0f, 512 },
                                             &n_dens) == -2);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
