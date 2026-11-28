
/* blade: grass blade bending under wind, with stiffness and height. */
#include <stdio.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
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

/* required lift of the culling volume's top plane (metres).
   Blade roots are anchored on the ground at y=0; a blade only ever reaches
   its own height (bending lowers the tip, it never raises it). The top
   plane must therefore sit at the tallest blade's height, so the lift is
   simply max blade height over the ground-hugging plane. */
static int clip_top_lift(float max_blade_height, float* out) {
    if (max_blade_height <= 0.0f) return -1;
    *out = max_blade_height;
    return 0;
}

/* farthest distance at which a blade of height h still projects to at
   least min_pixels: h / (D * pixel_angle) >= min_pixels. */
static int far_visibility(float blade_height, float pixel_angle,
                          float min_pixels, float* out) {
    if (blade_height <= 0.0f || pixel_angle <= 0.0f || min_pixels <= 0.0f) return -1;
    *out = blade_height / (pixel_angle * min_pixels);
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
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

    /* clip-volume fix: lift = tallest blade height (0.8 m) */
    float lift = 0.0f;
    check("lift_ok", clip_top_lift(tall.height, &lift) == 0);
    check("lift_value", fabsf(lift - 0.8f) < 1e-6f);
    check("lift_bad_height", clip_top_lift(0.0f, &lift) == -1);

    /* after the lift, the 0.8 m blade stays >= 1 px tall out to 800 m */
    float D = 0.0f;
    check("far_ok", far_visibility(tall.height, 0.001f, 1.0f, &D) == 0);
    check("far_value", fabsf(D - 800.0f) < 1e-3f);
    check("far_bad_args", far_visibility(0.8f, 0.0f, 1.0f, &D) == -1);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
