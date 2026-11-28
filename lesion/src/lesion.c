
/* lesion: disease spots on grass blades — pixel size, draw cutoff, colour over time. */
#include <stdio.h>
#include <math.h>

/* spot diameter in screen pixels: world size over world-per-pixel */
static int lesion_pixels(float size, float distance, float pixel_angle, float* out) {
    if (size < 0.0f || distance <= 0.0f || pixel_angle <= 0.0f) return -1;
    *out = size / (distance * pixel_angle);
    return 0;
}

/* draw weight: 0 below 1 px (invisible), ramps to 1 at 3 px (clearly visible) */
static int lesion_alpha(float pixels, float* out) {
    if (pixels < 0.0f) return -1;
    if (pixels < 1.0f) { *out = 0.0f; return 0; }
    if (pixels >= 3.0f) { *out = 1.0f; return 0; }
    *out = (pixels - 1.0f) * 0.5f;
    return 0;
}

/* spot colour from disease progress t (0..1) and chlorophyll residual c (0..1).
   stage(t): light yellow -> brown -> grey; chlorophyll blends healthy green back in. */
static int lesion_color(float t, float c, float* r, float* g, float* b) {
    if (!r || !g || !b) return -1;
    if (t < 0.0f || t > 1.0f || c < 0.0f || c > 1.0f) return -2;
    float sr, sg, sb;
    if (t < 0.5f) {                    /* light yellow -> brown */
        float k = t * 2.0f;
        sr = 0.86f + (0.45f - 0.86f) * k;
        sg = 0.78f + (0.30f - 0.78f) * k;
        sb = 0.32f + (0.14f - 0.32f) * k;
    } else {                           /* brown -> grey */
        float k = (t - 0.5f) * 2.0f;
        sr = 0.45f + (0.55f - 0.45f) * k;
        sg = 0.30f + (0.55f - 0.30f) * k;
        sb = 0.14f + (0.52f - 0.14f) * k;
    }
    /* healthy blade green, weighted by remaining chlorophyll */
    *r = c * 0.28f + (1.0f - c) * sr;
    *g = c * 0.55f + (1.0f - c) * sg;
    *b = c * 0.20f + (1.0f - c) * sb;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

/* reference numbers, all required within 10% */
static void check_near(const char* name, float got, float want) {
    check(name, fabsf(got - want) <= 0.1f * want);
}

int main(void) {
    const float pixel_angle = 0.001f;   /* rad per pixel, as in density tests */
    const float blade_width = 0.02f;    /* a spot cannot outgrow the blade */

    float px = 0.0f;
    check("px_ok", lesion_pixels(0.02f, 10.0f, pixel_angle, &px) == 0);
    check_near("px_value", px, 2.0f);
    check("bad_distance", lesion_pixels(0.02f, 0.0f, pixel_angle, &px) == -1);

    /* number 1: a blade-width spot is clearly visible (3 px) only inside ~6.7 m */
    float d_clear = blade_width / (3.0f * pixel_angle);
    check_near("d_clear_6_7m", d_clear, 6.7f);

    /* number 2: beyond ~20 m even a blade-width spot drops under 1 px */
    float d_gone = blade_width / (1.0f * pixel_angle);
    check_near("d_gone_20m", d_gone, 20.0f);
    lesion_pixels(blade_width, d_gone + 1.0f, pixel_angle, &px);
    check("gone_beyond", px < 1.0f);

    /* number 3: at the nearest detail distance (1 m) a spot needs ~3 mm to read */
    float s_min = 3.0f * 1.0f * pixel_angle;
    check_near("s_min_3mm", s_min, 0.003f);

    float a = 1.0f;
    check("alpha_invisible", lesion_alpha(0.5f, &a) == 0 && a == 0.0f);
    check("alpha_clear", lesion_alpha(3.0f, &a) == 0 && a == 1.0f);
    lesion_alpha(2.0f, &a);
    check("alpha_ramp", a > 0.0f && a < 1.0f);

    float r = 0.0f, g = 0.0f, b = 0.0f;
    check("color_ok", lesion_color(0.0f, 0.0f, &r, &g, &b) == 0);
    check("early_yellow", r > g && g > b);            /* light yellow */
    lesion_color(0.5f, 0.0f, &r, &g, &b);
    check("mid_brown", r > g && g > b && r < 0.6f);   /* brown, darker */
    lesion_color(1.0f, 0.0f, &r, &g, &b);
    check("late_grey", fabsf(r - g) < 0.05f && fabsf(g - b) < 0.05f);
    lesion_color(0.5f, 1.0f, &r, &g, &b);
    check("full_chlorophyll_green", g > r && g > b);  /* chlorophyll wins */
    check("bad_progress", lesion_color(1.5f, 0.0f, &r, &g, &b) == -2);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
