
/* sound: grass-rustle model from wind-driven blade contact physics.
 *
 * two frequency layers:
 *   sway layer (sub-audio, ~1 Hz): cantilever first mode, sets the loudness rhythm
 *   friction layer (audio, kHz):    hertz contact resonance, sets the spectrum
 *
 * the spectrum of a size class is log-normal; a mixed field collapses to one
 * log-normal by moment matching. the self-test integrates a 200-bin mixture as
 * ground truth and asserts the collapsed envelope stays within 10% pointwise.
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* --- material and calibration constants -------------------------------- */
#define C_BEAM      191.6f   /* beta1^2/8pi * sqrt(E/rho), E=1.5GPa rho=800 */
#define RHO_A       1.225f   /* air density, kg/m3 */
#define DRAG_CD     1.2f
#define E_YOUNG     1.5e9f   /* grass blade young's modulus, Pa */
#define ALLO_A      6086.0f  /* elastic-similarity allometry: h = A * d^1.5 */

#define F_REF       5000.0f  /* calibration: Hz at the reference point */
#define D_REF       0.003f
#define H_REF       1.0f
#define U_REF       3.0f

#define SIGMA_C     0.35f    /* contact-resonance intrinsic spread, ln units */
#define SIGMA_M     0.10f    /* material scatter */
#define V_THRESH    0.05f    /* soft onset speed, m/s */

/* --- sway layer: cantilever first mode --------------------------------- */

/* first-mode sway frequency: fs = C * d / h^2 */
static int sway_freq(float h, float d, float* out) {
    if (!out) return -1;
    if (h <= 0.0f || d <= 0.0f) return -2;
    *out = C_BEAM * d / (h * h);
    return 0;
}

/* inertia low-pass of blade response to gust temporal frequency fg */
static int gust_gain(float fg, float fs, float* out) {
    if (!out) return -1;
    if (fs <= 0.0f || fg < 0.0f) return -2;
    *out = 1.0f / sqrtf(1.0f + (fg / fs) * (fg / fs));
    return 0;
}

/* quasi-static tip-deflection coefficient K_delta in delta = K * U^2.
 * uniform drag load on a cantilever: delta = q h^4 / (8 E I), q ~ d U^2 */
static int deflection_coeff(float h, float d, float* out) {
    if (!out) return -1;
    if (h <= 0.0f || d <= 0.0f) return -2;
    *out = 4.0f * RHO_A * DRAG_CD / (M_PI * E_YOUNG)
         * (h * h * h * h) / (d * d * d);
    return 0;
}

/* tip sway speed: friction-strength input. v = 2 K * gain * U * |dU/dt| */
static int tip_speed(float k_delta, float gain, float u, float dudt, float* out) {
    if (!out) return -1;
    if (k_delta < 0.0f || gain < 0.0f || u < 0.0f) return -2;
    *out = 2.0f * k_delta * gain * u * fabsf(dudt);
    return 0;
}

/* --- friction layer: hertz contact resonance --------------------------- */

/* spectral centre of the rubbing sound.
 * fc = Fref * (U/Uref)^(1/3) * (h/href)^(1/6) * (d/dref)^(-7/6)
 * thicker stem => lower frequency; stronger wind => slightly higher. */
static int friction_center(float u, float h, float d, float* out) {
    if (!out) return -1;
    if (u <= 0.0f || h <= 0.0f || d <= 0.0f) return -2;
    *out = F_REF
         * powf(u / U_REF, 1.0f / 3.0f)
         * powf(h / H_REF, 1.0f / 6.0f)
         * powf(d / D_REF, -7.0f / 6.0f);
    return 0;
}

/* --- loudness envelope ------------------------------------------------- */

/* amplitude of one blade: linear in sway speed with a soft onset gate,
 * so a static contact (v=0) makes no sound */
static float loudness(float v) {
    if (v <= 0.0f) return 0.0f;
    return v * (v * v) / (v * v + V_THRESH * V_THRESH);
}

/* --- log-normal spectral envelope -------------------------------------- */

/* log-normal density of frequency f; mu = ln fc, sigma is the ln-spread */
static float lognorm_pdf(float f, float mu, float sigma) {
    if (f <= 0.0f || sigma <= 0.0f) return 0.0f;
    float z = (logf(f) - mu) / sigma;
    return expf(-0.5f * z * z) / (f * sigma * sqrtf(2.0f * M_PI));
}

/* spread of one size class: contact width + gust modulation + material */
static float class_sigma(float u_cv) {
    float sg = u_cv / 3.0f;
    return sqrtf(SIGMA_C * SIGMA_C + sg * sg + SIGMA_M * SIGMA_M);
}

/* collapse n power-weighted classes into one log-normal (moment matching) */
static int mixture_envelope(int n, const float* weights, const float* fc,
                            float sigma_k, float* mu_out, float* sigma_out) {
    if (n <= 0 || !weights || !fc || !mu_out || !sigma_out) return -1;
    float wsum = 0.0f, mu = 0.0f;
    for (int k = 0; k < n; k++) {
        if (weights[k] < 0.0f || fc[k] <= 0.0f) return -2;
        wsum += weights[k];
        mu += weights[k] * logf(fc[k]);
    }
    if (wsum <= 0.0f) return -3;
    mu /= wsum;
    float var = 0.0f;
    for (int k = 0; k < n; k++) {
        float dl = logf(fc[k]) - mu;
        var += weights[k] * (sigma_k * sigma_k + dl * dl);
    }
    var /= wsum;
    *mu_out = mu;
    *sigma_out = sqrtf(var);
    return 0;
}

/* --- tests ------------------------------------------------------------- */
static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

/* envelope accuracy: 200-bin fine mixture is the ground truth; the closed
 * moment-matched log-normal is the model. pointwise error relative to peak,
 * over the +/-3-sigma passband, must stay under 10%. */
static void test_envelope_error(void) {
    enum { N = 200, M = 401 };
    float dmin = 0.0005f, dmax = 0.002f;
    float fc[N], w[N];
    float sigma_k = class_sigma(0.4f);    for (int k = 0; k < N; k++) {
        float t = (float)k / (N - 1);
        float d = dmin * powf(dmax / dmin, t);   /* uniform in log d */
        float h = ALLO_A * powf(d, 1.5f);
        friction_center(U_REF, h, d, &fc[k]);
        w[k] = 1.0f;
    }
    float mu = 0.0f, sig = 0.0f;
    mixture_envelope(N, w, fc, sigma_k, &mu, &sig);

    float lo = mu - 3.0f * sig, hi = mu + 3.0f * sig;
    float worst = 0.0f, peak = 0.0f;
    for (int j = 0; j < M; j++) {
        float x = lo + (hi - lo) * (float)j / (M - 1);
        float f = expf(x);
        float truth = 0.0f;
        for (int k = 0; k < N; k++)
            truth += lognorm_pdf(f, logf(fc[k]), sigma_k);
        truth /= N;
        float model = lognorm_pdf(f, mu, sig);
        if (truth > peak) peak = truth;
        float e = fabsf(model - truth);
        if (e > worst) worst = e;
    }
    float eps = worst / peak;
    printf("envelope_error=%.4f\n", eps);
    printf("sigma_mix=%.3f full3db_octaves=%.3f Q=%.3f\n",
           sig, 2.40f * sig, 0.425f / sig);
    check("envelope_under_10pct", eps < 0.10f);
}

/* loudness rhythm must share the gust period: autocorrelate the envelope
 * of a sinusoidal gust and read off its first peak. */
static void test_rhythm_sync(void) {
    enum { NS = 1024 };
    float fg = 1.0f, u0 = 2.0f, ag = 1.0f, span = 4.0f;
    float h = 0.6f, d = 0.0015f;
    float fs, kd, gain;
    sway_freq(h, d, &fs);
    deflection_coeff(h, d, &kd);
    gust_gain(fg, fs, &gain);

    float amp[NS], dt = span / NS;
    for (int i = 0; i < NS; i++) {
        float t = i * dt;
        float ph = 2.0f * M_PI * fg * t;
        float u = u0 + ag * sinf(ph);
        float dudt = ag * 2.0f * M_PI * fg * cosf(ph);
        float v = 0.0f;
        tip_speed(kd, gain, u, dudt, &v);
        amp[i] = loudness(v);
    }
    int minlag = (int)(0.75f / (fg * dt));
    int maxlag = (int)(1.25f / (fg * dt));
    int best = minlag;
    float bestac = -1.0f;
    for (int lag = minlag; lag <= maxlag && lag < NS / 2; lag++) {
        float ac = 0.0f;
        for (int i = 0; i + lag < NS; i++) ac += amp[i] * amp[i + lag];
        if (ac > bestac) { bestac = ac; best = lag; }
    }
    float period = best * dt;
    float err = fabsf(period - 1.0f / fg) / (1.0f / fg);
    printf("rhythm_period=%.3f gust_period=%.3f err=%.4f\n",
           period, 1.0f / fg, err);
    check("rhythm_matches_gust", err < 0.10f);
}

/* power-weighted spectral centroid of a gaussian gust envelope over a field */
static float field_centroid(int np, const float* fc, float L,
                            float s_peak, float gust_w) {
    float wsum = 0.0f, acc = 0.0f;
    for (int i = 0; i < np; i++) {
        float s = L * (float)i / (np - 1);
        float g = expf(-0.5f * (s - s_peak) * (s - s_peak) / (gust_w * gust_w));
        float wgt = g * g;              /* loudness ~ speed proxy squared */
        wsum += wgt;
        acc += wgt * fc[i];
    }
    return acc / wsum;
}

/* a gust crossing a tall-short-tall field must glide low -> high -> low */
static void test_pitch_glide(void) {
    enum { NP = 201 };
    float L = 20.0f, hbar = 0.6f, m = 0.55f, w0 = 2.0f;
    float h[NP], dd[NP], fc[NP];
    for (int i = 0; i < NP; i++) {
        float s = L * (float)i / (NP - 1);
        h[i] = hbar * (1.0f + m * cosf(2.0f * M_PI * s / L));
        dd[i] = powf(h[i] / ALLO_A, 2.0f / 3.0f);
        friction_center(U_REF, h[i], dd[i], &fc[i]);
    }
    float f_end0 = field_centroid(NP, fc, L, 0.0f, w0);
    float f_mid  = field_centroid(NP, fc, L, L / 2.0f, w0);
    float f_end1 = field_centroid(NP, fc, L, L, w0);
    printf("centroid_end=%.0f mid=%.0f glide_ratio=%.3f\n",
           f_end0, f_mid, f_mid / f_end0);
    check("glide_low_high_low", f_mid > f_end0 && f_mid > f_end1);
    check("glide_ends_match", fabsf(f_end1 - f_end0) / f_end0 < 0.10f);
    check("glide_audible", f_mid / f_end0 > 1.2f);
}

int main(void) {
    float fs = 0.0f, fc = 0.0f;

    /* sway layer lands in the sub-audio band */
    sway_freq(1.0f, 0.003f, &fs);
    check("sway_tall", fabsf(fs - 0.575f) < 0.02f);
    sway_freq(0.22f, 0.0005f, &fs);
    check("sway_short", fs > 1.5f && fs < 3.0f);
    check("sway_bad", sway_freq(0.0f, 0.001f, &fs) == -2);

    /* diameter law: thicker stem => lower friction frequency */
    float fc1, fc2;
    friction_center(3.0f, 1.0f, 0.003f, &fc1);
    friction_center(3.0f, 1.0f, 0.0015f, &fc2);
    check("reference_point", fabsf(fc1 - F_REF) < 1.0f);
    check("thicker_lower", fc1 < fc2);
    /* fixed h, the diameter exponent is -7/6 */
    float n = logf(fc2 / fc1) / logf(0.003f / 0.0015f);
    printf("diameter_exponent=%.4f\n", n);
    check("diameter_exponent_law", fabsf(n - 7.0f / 6.0f) < 0.01f);

    /* wind raises the centre weakly, height weakly the other way */
    float fc_wind, fc_h;
    friction_center(6.0f, 1.0f, 0.003f, &fc_wind);
    friction_center(3.0f, 0.5f, 0.003f, &fc_h);
    check("wind_raises", fc_wind > fc1);
    check("height_lowers", fc_h < fc1);
    check("friction_bad", friction_center(0.0f, 1.0f, 0.003f, &fc) == -2);

    /* loudness gate: silent when still, monotone with speed */
    check("loudness_silent", loudness(0.0f) == 0.0f);
    check("loudness_grows", loudness(0.3f) > loudness(0.1f));
    check("loudness_bounded", loudness(10.0f) < 10.0f);

    test_rhythm_sync();
    test_pitch_glide();
    test_envelope_error();

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
