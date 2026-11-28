
/* wind: gust propagation across a field, with a travelling wave. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* wind force at a point and time: base plus a travelling gust wave */
static float wind_at(float x, float z, float t, float dir_x, float dir_z,
                     float base, float gust_amp, float gust_wavelength, float gust_speed) {
    if (gust_wavelength <= 0.0f) return -1.0f;
    if (gust_speed < 0.0f) return -1.0f;
    float along = x * dir_x + z * dir_z;
    float phase = (along - gust_speed * t) / gust_wavelength * 2.0f * M_PI;
    return base + gust_amp * sinf(phase);
}

/* how long a gust takes to travel between two points along the wind */
static int gust_travel_time(float dx, float dz, float gust_speed, float* out) {
    if (gust_speed <= 0.0f) return -1;
    *out = sqrtf(dx*dx + dz*dz) / gust_speed;
    return 0;
}

/* variance of wind over a patch, used to judge whether blades look synchronised */
static int wind_variance(float side, float gust_wavelength, float gust_amp, float* out) {
    if (side <= 0.0f || gust_wavelength <= 0.0f) return -1;
    float ratio = side / gust_wavelength;
    if (ratio < 0.1f) { *out = 0.0f; return 0; }
    /* saturates at amp^2/2 for a fully uncorrelated patch */
    float sat = gust_amp * gust_amp * 0.5f;
    *out = sat * fminf(1.0f, ratio * ratio);
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    float w = wind_at(0, 0, 0, 1, 0, 2.0f, 1.0f, 10.0f, 5.0f);
    check("base_at_origin", fabsf(w - 2.0f) < 1e-5f);

    float quarter = wind_at(2.5f, 0, 0, 1, 0, 2.0f, 1.0f, 10.0f, 5.0f);
    check("quarter_peak", fabsf(quarter - 3.0f) < 1e-5f);

    float t_later = wind_at(0, 0, 0.5f, 1, 0, 2.0f, 1.0f, 10.0f, 5.0f);
    check("gust_moves", fabsf(t_later - 2.0f) > 0.1f);

    check("bad_wavelength", wind_at(0, 0, 0, 1, 0, 2.0f, 1.0f, 0.0f, 5.0f) < 0.0f);

    float tt = 0.0f;
    check("travel_ok", gust_travel_time(0, 10, 5, &tt) == 0);
    check("travel_value", fabsf(tt - 2.0f) < 1e-5f);
    check("bad_speed", gust_travel_time(0, 10, 0, &tt) == -1);

    float var = 0.0f;
    check("var_tiny", wind_variance(0.1f, 10.0f, 1.0f, &var) == 0 && var == 0.0f);
    check("var_grows", wind_variance(20.0f, 10.0f, 1.0f, &var) == 0 && var > 0.0f);
    check("var_saturates", fabsf(var - 0.5f) < 1e-5f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
