/* temporal: splitting grass motion into a slow part that can be accumulated
   across frames and a fast part that cannot. */
#include <stdio.h>
#include <math.h>

/* slow drift: the whole blade travels with the wind field.
   period is the time for one base gust cycle. */
static int drift_timescale(float gust_period, float* out) {
    if (gust_period <= 0.0f) return -1;
    *out = gust_period;
    return 0;
}

/* fast part: the blade tip shivers around its bent rest shape.
   amplitude is the tip swing, frequency is the shiver rate. */
static int sway_timescale(float amplitude, float frequency, float* out) {
    if (amplitude < 0.0f || frequency <= 0.0f) return -1;
    *out = 1.0f / frequency;
    return 0;
}

/* fraction of the motion that is slow enough to accumulate.
   0 when the fast part is as slow as the drift (or slower): all movement
   changes frame to frame, so no history can be trusted. rises toward 1
   as the fast part gets much faster than the slow one. */
static int accum_weight(float slow_tau, float fast_tau, float* out) {
    if (slow_tau <= 0.0f || fast_tau <= 0.0f) return -1;
    float ratio = fast_tau / slow_tau;
    if (ratio >= 1.0f) { *out = 0.0f; return 0; }
    *out = 1.0f - ratio;
    return 0;
}

/* largest ghost (in pixels of trailing offset) allowed. only the slow
   fraction of one frame's motion may trail, and never more than
   max_pixels. with no accumulable motion the trail is exactly zero. */
static int ghost_limit(float on_screen_speed, float frame_dt, float weight,
                       float max_pixels, float* out) {
    if (on_screen_speed < 0.0f || frame_dt <= 0.0f || max_pixels < 0.0f) return -1;
    if (weight < 0.0f || weight > 1.0f) return -1;
    float offset = on_screen_speed * frame_dt * weight;
    if (offset > max_pixels) offset = max_pixels;
    *out = offset;
    return 0;
}

/* recommend whether to accumulate, and with which weight and limit */
static int decide(float gust_period, float sway_amplitude, float sway_frequency,
                  float on_screen_speed, float frame_dt, float max_pixels,
                  float* weight_out, float* limit_out) {
    if (!weight_out || !limit_out) return -1;
    float slow_tau = 0.0f, fast_tau = 0.0f;
    if (drift_timescale(gust_period, &slow_tau) != 0) return -2;
    if (sway_timescale(sway_amplitude, sway_frequency, &fast_tau) != 0) return -3;
    float w = 0.0f;
    if (accum_weight(slow_tau, fast_tau, &w) != 0) return -4;
    float lim = 0.0f;
    if (ghost_limit(on_screen_speed, frame_dt, w, max_pixels, &lim) != 0) return -5;
    *weight_out = w;
    *limit_out = lim;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    float tau = 0.0f;
    check("drift_ok", drift_timescale(2.0f, &tau) == 0 && tau == 2.0f);
    check("bad_drift", drift_timescale(0.0f, &tau) == -1);

    check("sway_ok", sway_timescale(0.1f, 8.0f, &tau) == 0);
    check("sway_value", fabsf(tau - 0.125f) < 1e-6f);
    check("bad_sway_freq", sway_timescale(0.1f, 0.0f, &tau) == -1);
    check("bad_sway_amp", sway_timescale(-0.1f, 8.0f, &tau) == -1);

    /* slow part 2 s, fast part 0.125 s: mostly slow, so a high weight */
    float w = 0.0f;
    check("weight_ok", accum_weight(2.0f, 0.125f, &w) == 0);
    check("weight_high", w > 0.9f && w < 1.0f);
    check("weight_value", fabsf(w - 0.9375f) < 1e-6f);
    check("weight_bad_slow", accum_weight(0.0f, 0.125f, &w) == -1);
    check("weight_bad_fast", accum_weight(2.0f, 0.0f, &w) == -1);

    /* fast part as slow as (or slower than) the drift: no history is safe */
    check("weight_equal", accum_weight(0.5f, 0.5f, &w) == 0 && w == 0.0f);
    check("weight_fast_slower", accum_weight(0.1f, 2.0f, &w) == 0 && w == 0.0f);

    float lim = 0.0f;
    /* 1200 px/s at 60 Hz is 20 px/frame; weight 0 -> no trail at all */
    check("ghost_none", ghost_limit(1200.0f, 1.0f / 60.0f, 0.0f, 8.0f, &lim) == 0 &&
                        lim == 0.0f);
    /* same speed at weight 0.5 -> half a frame of trail, under the cap */
    check("ghost_half", ghost_limit(1200.0f, 1.0f / 60.0f, 0.5f, 16.0f, &lim) == 0 &&
                        fabsf(lim - 10.0f) < 1e-5f);
    /* slow motion, full weight -> the 8 px budget must clamp */
    check("ghost_capped", ghost_limit(1200.0f, 1.0f / 60.0f, 0.9375f, 8.0f, &lim) == 0 &&
                          fabsf(lim - 8.0f) < 1e-5f);
    ghost_limit(0.0f, 1.0f / 60.0f, 0.9375f, 8.0f, &lim);
    check("ghost_zero_speed", lim == 0.0f);
    check("bad_weight", ghost_limit(1200.0f, 1.0f / 60.0f, 1.5f, 8.0f, &lim) == -1);
    check("bad_pixels", ghost_limit(1200.0f, 1.0f / 60.0f, 0.5f, -1.0f, &lim) == -1);

    float wt = 0.0f, lm = 0.0f;
    check("decide_ok", decide(2.0f, 0.1f, 8.0f, 1200.0f, 1.0f / 60.0f, 8.0f,
                              &wt, &lm) == 0);
    check("decide_weight", fabsf(wt - 0.9375f) < 1e-6f);
    check("decide_limit_capped", fabsf(lm - 8.0f) < 1e-5f);
    check("decide_bad_period", decide(0.0f, 0.1f, 8.0f, 1200.0f, 1.0f / 60.0f, 8.0f,
                                      &wt, &lm) == -2);
    check("decide_null", decide(2.0f, 0.1f, 8.0f, 1200.0f, 1.0f / 60.0f, 8.0f, 0, &lm) == -1);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
