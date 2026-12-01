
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

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
