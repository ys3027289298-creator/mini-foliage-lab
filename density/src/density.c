
/* density: blade count per area and LOD fade. */
#include <stdio.h>
#include <math.h>

/* blades in a square patch of given side */
static int blade_count(float side, float per_square_meter, int* out) {
    if (side <= 0.0f || per_square_meter < 0.0f) return -1;
    float n = side * side * per_square_meter;
    if (n > 2.0e9f) return -2;
    *out = (int)(n + 0.5f);
    return 0;
}

/* spacing between neighbouring blades, measured in screen pixels.
   falls with distance; below one pixel the blades merge and must fade. */
static int screen_spacing(float blades_per_m2, float distance, float pixel_angle, float* out) {
    if (blades_per_m2 <= 0.0f || distance <= 0.0f || pixel_angle <= 0.0f) return -1;
    float spacing_world = 1.0f / sqrtf(blades_per_m2);
    float world_per_pixel = distance * pixel_angle;
    *out = spacing_world / world_per_pixel;
    return 0;
}

/* fade factor that keeps the on-screen spacing above a threshold */
static int lod_fade(float blades_per_m2, float distance, float pixel_angle,
                    float min_pixels, float* out) {
    if (min_pixels <= 0.0f) return -1;
    float sp = 0.0f;
    if (screen_spacing(blades_per_m2, distance, pixel_angle, &sp) != 0) return -2;
    if (sp >= min_pixels) { *out = 1.0f; return 0; }
    *out = sp / min_pixels;
    return 0;
}

/* density multiplier across the field boundary.
   dist: metres from the field edge (>= 0 inside, < 0 outside).
   band: transition width inside the edge; density ramps 0 -> 1 over it
   instead of jumping in one step, which removes the straight hard edge. */
static int edge_ramp(float dist, float band, float* out) {
    if (band <= 0.0f) return -1;
    if (dist <= 0.0f) { *out = 0.0f; return 0; }
    float f = dist / band;
    if (f > 1.0f) f = 1.0f;
    *out = f;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    int n = 0;
    check("count_ok", blade_count(10.0f, 400.0f, &n) == 0);
    check("count_value", n == 40000);
    check("count_scales_area", blade_count(20.0f, 400.0f, &n) == 0 && n == 160000);
    check("bad_side", blade_count(0.0f, 400.0f, &n) == -1);

    float sp = 0.0f;
    check("sp_ok", screen_spacing(400.0f, 10.0f, 0.001f, &sp) == 0);
    check("sp_positive", sp > 0.0f);

    float near_sp = 0.0f, far_sp = 0.0f;
    screen_spacing(400.0f, 5.0f, 0.001f, &near_sp);
    screen_spacing(400.0f, 50.0f, 0.001f, &far_sp);
    check("sp_falls_with_distance", far_sp < near_sp);
    check("sp_tenth_rule", fabsf(far_sp / near_sp - 0.1f) < 1e-4f);

    float f = 0.0f;
    check("fade_near_full", lod_fade(400.0f, 1.0f, 0.001f, 1.0f, &f) == 0 && f == 1.0f);
    check("fade_far_less", lod_fade(400.0f, 200.0f, 0.001f, 1.0f, &f) == 0 && f < 1.0f);
    check("fade_nonneg", f >= 0.0f);

    check("bad_min_pixels", lod_fade(400.0f, 10.0f, 0.001f, 0.0f, &f) == -1);

    /* edge transition: band = half the 10 m gust wavelength = 5 m */
    const float band = 5.0f;
    float r = -1.0f;
    check("ramp_ok", edge_ramp(2.5f, band, &r) == 0);
    check("ramp_outside_zero", edge_ramp(-1.0f, band, &r) == 0 && r == 0.0f);
    check("ramp_at_edge_zero", edge_ramp(0.0f, band, &r) == 0 && r == 0.0f);
    check("ramp_inside_full", edge_ramp(band, band, &r) == 0 && r == 1.0f);
    check("ramp_deep_full", edge_ramp(99.0f, band, &r) == 0 && r == 1.0f);
    edge_ramp(2.5f, band, &r);
    check("ramp_halfway", fabsf(r - 0.5f) < 1e-6f);
    check("ramp_bad_band", edge_ramp(1.0f, 0.0f, &r) == -1);
    /* 5 m world band seen at D=100 m with 0.001 rad/px spans 50 pixels */
    float ramp_px = band / (100.0f * 0.001f);
    check("ramp_pixel_width", fabsf(ramp_px - 50.0f) < 1e-4f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
