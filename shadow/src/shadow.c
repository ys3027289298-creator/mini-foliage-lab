
/* shadow: distance culling for grass blade shadows.
   all functions are pure: same inputs give the same number, every run. */
#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* focal length in pixels: half the viewport over tan(half fov) */
static int focal_pixels(float viewport_height, float fov_y_deg, float* out) {
    if (viewport_height <= 0.0f) return -1;
    if (fov_y_deg <= 0.0f || fov_y_deg >= 180.0f) return -2;
    float half_rad = fov_y_deg * (float)M_PI / 360.0f;
    *out = 0.5f * viewport_height / tanf(half_rad);
    return 0;
}

/* on-screen size of a world length at a distance:
   px = world_len * focal_px * scale / distance */
static int screen_pixels(float world_len, float distance, float focal_px,
                         float scale, float* out) {
    if (world_len < 0.0f) return -1;
    if (distance <= 0.0f || focal_px <= 0.0f || scale <= 0.0f) return -2;
    *out = world_len * focal_px * scale / distance;
    return 0;
}

/* shadow length of a vertical blade on flat ground: height / tan(elevation).
   low sun stretches it; at noon it shrinks to nothing. */
static int shadow_length(float blade_height, float sun_elev_deg, float* out) {
    if (blade_height < 0.0f) return -1;
    if (sun_elev_deg <= 0.0f || sun_elev_deg > 90.0f) return -2;
    float rad = sun_elev_deg * (float)M_PI / 180.0f;
    *out = blade_height / tanf(rad);
    return 0;
}

/* cutoff distance: beyond it a blade's shadow covers less than min_pixels
   on screen and is not worth writing into the shadow map.
   effective size = max(blade width, stretched shadow length);
   solving px = size * focal * scale / d = min_pixels gives
   d = size * focal_px * scale / min_pixels, clamped to the map range. */
static int shadow_cutoff(float blade_width, float blade_height, float sun_elev_deg,
                         float focal_px, float scale, float min_pixels,
                         float max_range, float* out) {
    if (blade_width <= 0.0f) return -1;
    if (focal_px <= 0.0f || scale <= 0.0f || min_pixels <= 0.0f) return -2;
    if (max_range <= 0.0f) return -3;
    float len = 0.0f;
    if (shadow_length(blade_height, sun_elev_deg, &len) != 0) return -4;
    float size = blade_width > len ? blade_width : len;
    float d = size * focal_px * scale / min_pixels;
    *out = d < max_range ? d : max_range;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    float f = 0.0f;
    /* 1080p, 60 deg vertical fov */
    check("focal_ok", focal_pixels(1080.0f, 60.0f, &f) == 0);
    check("focal_value", fabsf(f - 935.307f) < 0.01f);
    check("focal_bad_fov", focal_pixels(1080.0f, 0.0f, &f) == -2);

    float px = 0.0f;
    check("px_ok", screen_pixels(0.01f, 10.0f, 935.307f, 1.0f, &px) == 0);
    check("px_value", fabsf(px - 0.9353f) < 1e-3f);
    check("px_scales", screen_pixels(0.01f, 10.0f, 935.307f, 2.0f, &px) == 0 &&
                       fabsf(px - 1.8706f) < 1e-3f);

    float len = 0.0f;
    check("len_noon_zero", shadow_length(0.5f, 90.0f, &len) == 0 && len < 1e-4f);
    check("len_45_equals_h", shadow_length(0.5f, 45.0f, &len) == 0 &&
                             fabsf(len - 0.5f) < 1e-4f);
    check("len_low_sun_long", shadow_length(0.5f, 10.0f, &len) == 0 && len > 2.8f);
    check("len_bad_elev", shadow_length(0.5f, 0.0f, &len) == -2);

    /* 1 cm wide, 0.5 m tall blade; 1080p60; 1 px threshold; 150 m map range */
    float noon = 0.0f, dusk = 0.0f, noon2 = 0.0f;
    check("cut_noon_ok", shadow_cutoff(0.01f, 0.5f, 90.0f, 935.307f, 1.0f,
                                       1.0f, 150.0f, &noon) == 0);
    check("cut_noon_value", fabsf(noon - 9.35307f) < 1e-3f);
    check("cut_dusk_ok", shadow_cutoff(0.01f, 0.5f, 10.0f, 935.307f, 1.0f,
                                       1.0f, 150.0f, &dusk) == 0);
    check("cut_dusk_clamped", dusk == 150.0f);
    float unclamped = 0.0f;
    shadow_cutoff(0.01f, 0.5f, 10.0f, 935.307f, 1.0f, 1.0f, 1.0e9f, &unclamped);
    check("cut_dusk_unclamped", unclamped > 2600.0f && unclamped < 2700.0f);
    float el60 = 0.0f, el30 = 0.0f;
    shadow_cutoff(0.01f, 0.5f, 60.0f, 935.307f, 1.0f, 1.0f, 1.0e9f, &el60);
    shadow_cutoff(0.01f, 0.5f, 30.0f, 935.307f, 1.0f, 1.0f, 1.0e9f, &el30);
    check("cut_monotonic_elev", el30 > el60 && el60 > noon);
    /* reproducibility: identical inputs, identical bits */
    shadow_cutoff(0.01f, 0.5f, 90.0f, 935.307f, 1.0f, 1.0f, 150.0f, &noon2);
    check("cut_repeatable", memcmp(&noon, &noon2, sizeof(float)) == 0);
    check("cut_bad_width", shadow_cutoff(0.0f, 0.5f, 90.0f, 935.307f, 1.0f,
                                         1.0f, 150.0f, &f) == -1);
    check("cut_bad_range", shadow_cutoff(0.01f, 0.5f, 90.0f, 935.307f, 1.0f,
                                         1.0f, 0.0f, &f) == -3);

    printf("noon_cutoff_m=%.2f\ndusk_cutoff_m=%.2f\n", noon, dusk);
    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
