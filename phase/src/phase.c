
/* phase: a low-resolution phase map shared by every blade, replacing
   per-blade bending.  One cell stores the wave phase for the blades standing
   in it; a blade looks up its cell instead of evaluating sin() itself.

   The map is defined by three derived numbers (see phase/README.md):
     cell size   p = lambda * phi / pi          (phi = accepted phase error)
     resolution  N = ceil(side / p)             (texels per edge)
     refresh     f = 2*pi*v / (phi * lambda)    (Hz, v = gust speed)
     vram        N*N*4 bytes                    (RGBA8 per texel)  */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* Phase stored at a cell centre is exact there and off by up to pi*p/lambda
   at the cell edge.  Solving pi*p/lambda = phi gives the largest cell that
   keeps the error under phi.  A cell at or above lambda/2 folds neighbouring
   crests into one value -- that is the "whole patches topple together" case,
   so phi must stay below pi/2. */
static int cell_size(float wavelength, float phi, float* out) {
    if (wavelength <= 0.0f || phi <= 0.0f) return -1;
    if (phi >= M_PI * 0.5f) return -2;      /* p >= lambda/2, aliases */
    *out = wavelength * phi / M_PI;
    return 0;
}

/* cells along one edge needed to cover the field, rounded up */
static int resolution(float side, float wavelength, float phi, int* out) {
    if (side <= 0.0f) return -1;
    float p = 0.0f;
    if (cell_size(wavelength, phi, &p) != 0) return -2;
    float n = ceilf(side / p);
    if (n > 4096.0f) return -3;             /* vram cap */
    if (n < 1.0f) n = 1.0f;
    *out = (int)n;
    return 0;
}

/* error left after rounding the cell size up to a whole grid step */
static int quantisation_error(float side, float wavelength, float phi, float* out) {
    int n = 0;
    if (resolution(side, wavelength, phi, &n) != 0) return -1;
    float p = side / (float)n;
    *out = M_PI * p / wavelength;
    return 0;
}

/* A snapshot taken at t0 is wrong by 2*pi*v*dt/lambda at t0+dt.  Holding that
   under phi gives a refresh period T = phi*lambda/(2*pi*v), i.e. the rate
   below.  This is deliberately far under the frame rate: the gust wall moves
   metres per second, not metres per frame. */
static int update_hz(float gust_speed, float wavelength, float phi, float* out) {
    if (gust_speed <= 0.0f || wavelength <= 0.0f) return -1;
    if (phi <= 0.0f || phi >= M_PI * 0.5f) return -2;
    *out = 2.0f * M_PI * gust_speed / (phi * wavelength);
    return 0;
}

/* one RGBA8 texel per cell, four bytes */
static int vram_bytes(int res, int channels, float* out) {
    if (res <= 0 || res > 4096 || channels <= 0 || channels > 4) return -1;
    *out = (float)res * (float)res * (float)channels;
    return 0;
}

/* analytic phase of the travelling gust wave, same form as wind.c */
static float phase_at(float x, float z, float dir_x, float dir_z,
                      float t, float gust_speed, float wavelength) {
    float along = x * dir_x + z * dir_z;
    return (along - gust_speed * t) / wavelength * 2.0f * M_PI;
}

/* what a blade actually reads: the phase of its cell centre */
static float phase_lookup(float x, float z, float dir_x, float dir_z,
                          float t, float gust_speed, float wavelength, float cell) {
    float qx = (floorf(x / cell) + 0.5f) * cell;
    float qz = (floorf(z / cell) + 0.5f) * cell;
    return phase_at(qx, qz, dir_x, dir_z, t, gust_speed, wavelength);
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    const float lambda = 10.0f;      /* gust wavelength, from wind.c */
    const float v = 5.0f;            /* gust speed, from wind.c */
    const float side = 64.0f;        /* field edge */
    const float phi = (float)M_PI * 0.25f;  /* accept 1/8 cycle of phase error */

    float p = 0.0f;
    check("cell_ok", cell_size(lambda, phi, &p) == 0);
    check("cell_quarter_wave", fabsf(p - 2.5f) < 1e-5f);
    check("cell_below_half_wave", p < lambda * 0.5f);
    check("alias_rejected", cell_size(lambda, (float)M_PI * 0.5f, &p) == -2);
    check("bad_lambda", cell_size(0.0f, phi, &p) == -1);

    int n = 0;
    check("res_ok", resolution(side, lambda, phi, &n) == 0);
    check("res_value", n == 26);                 /* ceil(64 / 2.5) */
    check("err_under_phi", quantisation_error(side, lambda, phi, &p) == 0 && p < phi);
    check("res_grows_with_field", resolution(128.0f, lambda, phi, &n) == 0 && n == 52);

    float f = 0.0f;
    check("hz_ok", update_hz(v, lambda, phi, &f) == 0);
    check("hz_value", fabsf(f - 4.0f) < 1e-4f);
    check("hz_scales_with_speed", update_hz(10.0f, lambda, phi, &f) == 0 && fabsf(f - 8.0f) < 1e-4f);
    check("hz_below_frame_rate", f < 60.0f);
    check("bad_speed", update_hz(0.0f, lambda, phi, &f) == -1);

    float vb = 0.0f;
    check("vram_ok", vram_bytes(26, 4, &vb) == 0);
    check("vram_value", fabsf(vb - 2704.0f) < 1e-3f);
    check("vram_quadratic", vram_bytes(52, 4, &vb) == 0 && fabsf(vb - 10816.0f) < 1e-3f);
    check("vram_negative", vram_bytes(-1, 4, &vb) == -1);

    /* blades in one cell share a phase: they topple as a patch */
    float a = phase_lookup(0.2f, 0.4f, 1, 0, 0.7f, v, lambda, 2.5f);
    float b = phase_lookup(1.4f, 1.9f, 1, 0, 0.7f, v, lambda, 2.5f);
    check("same_cell_same_phase", fabsf(a - b) < 1e-5f);

    /* neighbouring cells differ, so the wave still reads as a wave */
    float c = phase_lookup(3.0f, 0.0f, 1, 0, 0.0f, v, lambda, 2.5f);
    float d = phase_lookup(5.5f, 0.0f, 1, 0, 0.0f, v, lambda, 2.5f);
    check("neighbour_differs", fabsf(c - d) > 0.5f);

    /* lookup agrees with the analytic wave at cell centres */
    float centre = phase_at(1.25f, 1.25f, 1, 0, 0.3f, v, lambda);
    float looked = phase_lookup(1.0f, 1.0f, 1, 0, 0.3f, v, lambda, 2.5f);
    check("samples_cell_centre", fabsf(centre - looked) < 1e-5f);

    /* with a half-wave cell, one cell holds both crest and trough */
    float bad_cell = lambda * 0.5f;
    float q1 = phase_lookup(0.0f, 0.0f, 1, 0, 0.0f, v, lambda, bad_cell);
    float q2 = phase_lookup(2.0f, 0.0f, 1, 0, 0.0f, v, lambda, bad_cell);
    check("halfwave_collapses", fabsf(q1 - q2) < 1e-4f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
