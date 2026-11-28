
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

/* 2x2 coordinate transform from world (x,z) to wind-local (x',z'),
   stored column-major: [m00 m01; m10 m11].
   A proper rotation has determinant +1. A mirrored frame (one axis
   flipped) has determinant -1 and makes the phase sweep backwards, so
   blades sway against the wind. Caller must reject det < 0. */
static float mat2_det(float m00, float m01, float m10, float m11) {
    return m00 * m11 - m01 * m10;
}

/* gust phase in a transformed frame. Returns -1 when the frame is
   mirrored (det <= 0); otherwise the travelling-wave phase along the
   transformed wind axis. */
static int wind_phase_local(float m00, float m01, float m10, float m11,
                            float x, float z, float t,
                            float gust_wavelength, float gust_speed,
                            float* out) {
    if (gust_wavelength <= 0.0f || gust_speed < 0.0f) return -1;
    float det = mat2_det(m00, m01, m10, m11);
    if (det <= 0.0f) return -2;
    float lx = m00 * x + m01 * z;
    float phase = (lx - gust_speed * t) / gust_wavelength * 2.0f * M_PI;
    *out = phase;
    return 0;
}

/* angle (degrees) between the wind direction and the actual sway axis
 * implied by the transform: 0 for a proper frame, 180 for a mirror. */
static float sway_wind_angle_deg(float det) {
    return det > 0.0f ? 0.0f : 180.0f;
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

    /* wind-direction fix: a mirrored frame (x' = -x) has det -1 and must
       be rejected; a proper rotation has det +1 and the sway aligns. */
    float det_good = mat2_det(1.0f, 0.0f, 0.0f, 1.0f);
    float det_bad  = mat2_det(-1.0f, 0.0f, 0.0f, 1.0f);
    check("det_rotation_plus_one", fabsf(det_good - 1.0f) < 1e-6f);
    check("det_mirror_minus_one", fabsf(det_bad + 1.0f) < 1e-6f);
    check("sway_angle_good", fabsf(sway_wind_angle_deg(det_good) - 0.0f) < 1e-6f);
    check("sway_angle_bad", fabsf(sway_wind_angle_deg(det_bad) - 180.0f) < 1e-6f);

    float ph = 0.0f;
    check("phase_local_ok",
          wind_phase_local(1.0f, 0.0f, 0.0f, 1.0f, 10.0f, 0.0f, 0.0f, 10.0f, 5.0f, &ph) == 0);
    check("phase_local_rejects_mirror",
          wind_phase_local(-1.0f, 0.0f, 0.0f, 1.0f, 10.0f, 0.0f, 0.0f, 10.0f, 5.0f, &ph) == -2);
    /* proper frame: phase at one wavelength is 2pi, matching wind_at */
    wind_phase_local(1.0f, 0.0f, 0.0f, 1.0f, 10.0f, 0.0f, 0.0f, 10.0f, 5.0f, &ph);
    check("phase_local_value", fabsf(ph - 2.0f * M_PI) < 1e-4f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
