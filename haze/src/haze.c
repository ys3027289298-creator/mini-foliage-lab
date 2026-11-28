/* haze: aerial perspective for foliage, with separate extinction for the
   reflected and the transmitted part, and a refracted path length for the
   transmitted part.

   Air scatters blue out of the line of sight more than red, so distant grass
   drifts blue. The amount scattered in is Rayleigh, proportional to 1/lambda^4,
   and the fraction of the object still visible is exp(-sigma * d). Foliage is
   not opaque: the light that comes through a blade is attenuated at a
   different rate from the light reflected off its surface, so the two halves
   get their own coefficients:

       L_c(d) = R_c exp(-sigma_c d)                      reflected part
              + T_c exp(-(sigma_c/xi) kappa d)           transmitted part
              + W_c (1 - exp(-sigma_c d))                airlight scattered in

   sigma_c = s0 (550/lambda_c)^4, c = R,G,B
   xi       = sigma_transmit / sigma_reflect  (a leaf has xi ~ 1.5..3)
   W_c      = a0 (550/lambda_c)^4, haze colour at infinity
   kappa    = 1 / cos(theta - theta_t)        transmitted-light path factor
   theta_t  = asin(sin(theta)/n)              refraction at the blade surface

   kappa comes from the light not leaving along the line of sight: it leaves
   the far side at theta_t, so the chord it cuts through the haze per unit of
   sight-line distance is longer by 1/cos(theta - theta_t). The path difference
   rho = kappa - 1 grows with the view angle and with the refractive index, so
   the transmitted colour fades slightly faster toward the horizon than a flat
   Lambertian surface would. At theta = 60 deg, n = 1.4: theta_t = 38.21 deg,
   kappa = 1.0769, i.e. 7.7% more haze in front of the transmitted half.

   The colour shift is reported as chromaticity (r-R, g-G, b-B with each
   channel normalised to sum 1) relative to the un-hazed blade, so it is the
   number that tells you how blue the far grass is.
*/
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

#define LAM_R 610.0f
#define LAM_G 550.0f
#define LAM_B 465.0f
#define LAM_REF 550.0f

typedef struct {
    float reflect[3];    /* R,G,B albedo of reflected light */
    float transmit[3];   /* R,G,B albedo of transmitted light */
    float sigma0;        /* extinction at 550 nm, 1/m */
    float xi;            /* transmittance/reflectance extinction ratio, >0 */
    float air0;          /* airlight radiance at 550 nm */
    float ior;           /* refractive index of the blade, >=1 */
} Foliage;

/* Rayleigh wavelength weight, normalised to 1 at 550 nm */
static float band_weight(float lambda) {
    float r = LAM_REF / lambda;
    return r * r * r * r;
}

/* extinction coefficient of the reflected light, 1/m, per channel */
static void sigma_rgb(const Foliage* f, float out[3]) {
    const float lam[3] = { LAM_R, LAM_G, LAM_B };
    for (int c = 0; c < 3; c++) out[c] = f->sigma0 * band_weight(lam[c]);
}

/* how much longer the transmitted light's path through the haze is than the
   reflected light's, per unit of sight-line distance: 1/cos(theta-theta_t).
   theta is the angle from the surface normal (radians), equal to the view
   angle from the line of sight. Returns 1 for straight-on views. */
static int path_factor(float theta, float ior, float* out) {
    if (!out) return -1;
    if (ior < 1.0f) return -2;
    if (theta < 0.0f) return -3;
    if (theta >= (float)(M_PI / 2.0)) return -4;
    if (theta == 0.0f) { *out = 1.0f; return 0; }
    float s = sinf(theta) / ior;
    if (s > 1.0f) s = 1.0f;
    float theta_t = asinf(s);
    float d = theta - theta_t;
    float c = cosf(d);
    if (c <= 1e-6f) return -5;
    *out = 1.0f / c;
    return 0;
}

/* the same, but the effect stated as a fraction: rho = kappa - 1 */
static int path_excess(float theta, float ior, float* out) {
    float k = 0.0f;
    if (path_factor(theta, ior, &k) != 0) return -1;
    *out = k - 1.0f;
    return 0;
}

/* far colour of one channel */
static float channel_radiance(const Foliage* f, int c, float sigma, float dist,
                              float kappa) {
    const float lam[3] = { LAM_R, LAM_G, LAM_B };
    float sa = sigma * dist;
    float st = sigma / f->xi * kappa * dist;
    float air = f->air0 * band_weight(lam[c]);
    return f->reflect[c] * expf(-sa)
         + f->transmit[c] * expf(-st)
         + air * (1.0f - expf(-sa));
}

/* full far colour at distance dist and view angle theta */
static int far_colour(const Foliage* f, float dist, float theta, float out[3]) {
    if (!f || !out) return -1;
    if (dist < 0.0f) return -2;
    if (f->sigma0 < 0.0f || f->xi <= 0.0f || f->air0 < 0.0f) return -3;
    float k = 1.0f;
    if (path_factor(theta, f->ior, &k) != 0) return -4;
    float sig[3];
    sigma_rgb(f, sig);
    for (int c = 0; c < 3; c++)
        out[c] = channel_radiance(f, c, sig[c], dist, k);
    return 0;
}

/* chromaticity: each channel divided by the sum, sums to 1 */
static int chromaticity(const float rad[3], float out[3]) {
    float s = rad[0] + rad[1] + rad[2];
    if (s <= 0.0f) return -1;
    for (int c = 0; c < 3; c++) out[c] = rad[c] / s;
    return 0;
}

/* how the far colour is pushed away from the near colour, per channel,
   in chromaticity. dist is the far distance, theta the view angle. */
static int haze_shift(const Foliage* f, float dist, float theta, float out[3]) {
    if (!f || !out) return -1;
    if (dist <= 0.0f) return -2;
    float near_c[3], far_c[3];
    if (far_colour(f, 0.0f, theta, near_c) != 0) return -3;
    if (far_colour(f, dist, theta, far_c) != 0) return -3;
    float a[3], b[3];
    if (chromaticity(near_c, a) != 0) return -4;
    if (chromaticity(far_c, b) != 0) return -4;
    for (int c = 0; c < 3; c++) out[c] = b[c] - a[c];
    return 0;
}

/* magnitude of the chromaticity shift, a single "how blue is it" number */
static int haze_strength(const Foliage* f, float dist, float theta, float* out) {
    if (!out) return -1;
    float d[3];
    if (haze_shift(f, dist, theta, d) != 0) return -2;
    *out = sqrtf(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]);
    return 0;
}

/* --- spectral reference ---------------------------------------------------
   The three-channel form above is an approximation. To check it, the same
   physics is integrated over wavelength (380..720 nm in 2 nm steps), with
   each channel gathered through a 20 nm Gaussian response around its centre.
   The difference between the two shift vectors is the model error. */
static double ref_channel(const Foliage* f, int c, double sigma, double dist,
                          double theta, double lambda0, double hw) {
    double num = 0.0, den = 0.0;
    for (double l = 380.0; l <= 720.0; l += 2.0) {
        double w = exp(-0.5 * ((l - lambda0) / hw) * (l - lambda0) / hw);
        double r = 550.0 / l;
        double sg = sigma * r * r * r * r;
        double k = 1.0;
        if (theta > 0.0) {
            double s = sin(theta) / f->ior;
            if (s > 1.0) s = 1.0;
            k = 1.0 / cos(theta - asin(s));
        }
        double sa = sg * dist;
        double st = sg / f->xi * k * dist;
        double air = f->air0 * r * r * r * r;
        double v = f->reflect[c] * exp(-sa) + f->transmit[c] * exp(-st)
                 + air * (1.0 - exp(-sa));
        num += w * v;
        den += w;
    }
    return num / den;
}

static void ref_far(const Foliage* f, double dist, double theta, double out[3]) {
    const double lam[3] = { LAM_R, LAM_G, LAM_B };
    for (int c = 0; c < 3; c++)
        out[c] = ref_channel(f, c, (double)f->sigma0, dist, theta, lam[c], 20.0);
}

static double ref_shift_error(const Foliage* f, double dist, double theta) {
    double n[3], fa[3];
    ref_far(f, 0.0, theta, n);
    ref_far(f, dist, theta, fa);
    float m_near[3], m_far[3];
    far_colour(f, 0.0f, (float)theta, m_near);
    far_colour(f, (float)dist, (float)theta, m_far);
    double rs = n[0] + n[1] + n[2];
    double fs = fa[0] + fa[1] + fa[2];
    double ms = m_near[0] + m_near[1] + m_near[2];
    double mfs = m_far[0] + m_far[1] + m_far[2];
    double num = 0.0, den = 0.0;
    for (int c = 0; c < 3; c++) {
        double ref_d = fa[c] / fs - n[c] / rs;
        double mod_d = m_far[c] / mfs - m_near[c] / ms;
        num += (ref_d - mod_d) * (ref_d - mod_d);
        den += ref_d * ref_d;
    }
    return den > 0.0 ? sqrt(num / den) : 0.0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}
static int near(float a, float b, float tol) { return fabsf(a - b) <= tol; }

int main(void) {
    Foliage f = {
        { 0.07f, 0.16f, 0.05f },
        { 0.18f, 0.35f, 0.08f },
        0.0015f, 1.8f, 0.05f, 1.4f
    };

    /* Rayleigh: blue is scattered from the sight line ~2.96x as fast as red */
    float sig[3];
    sigma_rgb(&f, sig);
    check("sigma_green_is_s0", near(sig[1], 0.0015f, 1e-7f));
    check("sigma_blue_red_ratio", near(sig[2] / sig[0], 2.9615f, 1e-3f));
    check("sigma_red_less", sig[0] < sig[1] && sig[1] < sig[2]);

    /* zero distance: no scattered light, nothing lost. R+T only. */
    float c0[3];
    check("near_ok", far_colour(&f, 0.0f, 0.0f, c0) == 0);
    check("near_reflect_plus_transmit",
          near(c0[0], 0.25f, 1e-6f) && near(c0[1], 0.51f, 1e-6f) && near(c0[2], 0.13f, 1e-6f));

    /* distance erodes the object and adds blue airlight */
    float c800[3];
    check("far_ok", far_colour(&f, 800.0f, 0.0f, c800) == 0);
    check("far_red_dimmer", c800[0] < c0[0]);
    check("far_blue_loses_least",
          (c0[2] - c800[2]) / c0[2] < (c0[0] - c800[0]) / c0[0]);

    /* far chromaticity moves toward air (blue) */
    float ch_near[3], ch_far[3];
    chromaticity(c0, ch_near);
    chromaticity(c800, ch_far);
    check("far_chroma_red_up", ch_far[0] > ch_near[0]);
    check("far_chroma_green_down", ch_far[1] < ch_near[1]);
    check("far_chroma_blue_up", ch_far[2] > ch_near[2]);

    /* the reflected and transmitted parts decay at different rates */
    float ref_only = f.reflect[1] * expf(-sig[1] * 800.0f);
    float tr_only = f.transmit[1] * expf(-(sig[1] / f.xi) * 800.0f);
    check("reflect_attenuates_faster",
          ref_only / f.reflect[1] < tr_only / f.transmit[1]);

    /* transmitted light keeps its colour: a long way out, the object colour
       is carried by T (slower decay) rather than by R */
    float c8000[3];
    far_colour(&f, 8000.0f, 0.0f, c8000);
    check("transmit_survives",
          (c8000[1] - f.air0 * 1.0f) > 0.5f * f.transmit[1] * expf(-sig[1] / f.xi * 8000.0f));

    /* path factor: kappa = 1/cos(theta - theta_t), >= 1, grows with theta */
    float k0 = 0.0f, k45 = 0.0f, k60 = 0.0f, k75 = 0.0f;
    check("path_zero", path_factor(0.0f, 1.4f, &k0) == 0 && near(k0, 1.0f, 1e-6f));
    check("path_45", path_factor((float)(M_PI/4), 1.4f, &k45) == 0);
    check("path_60", path_factor((float)(M_PI/3), 1.4f, &k60) == 0);
    check("path_75", path_factor((float)(M_PI*75.0/180.0), 1.4f, &k75) == 0);
    check("path_45_value", near(k45, 1.03367f, 1e-4f));
    check("path_60_value", near(k60, 1.07692f, 1e-4f));
    check("path_monotone", k0 < k45 && k45 < k60 && k60 < k75);

    /* the path excess at 60 deg is the 7.69% figure */
    float rho = 0.0f;
    check("excess_60", path_excess((float)(M_PI/3), 1.4f, &rho) == 0
                       && near(rho, 0.076923f, 1e-4f));
    check("excess_zero_straight", path_excess(0.0f, 1.4f, &rho) == 0 && rho == 0.0f);

    /* higher index bends more, so the transmitted path is longer */
    float r_a = 0.0f, r_b = 0.0f;
    path_excess((float)(M_PI/3), 1.4f, &r_a);
    path_excess((float)(M_PI/3), 1.6f, &r_b);
    check("higher_ior_more_path", r_b > r_a);

    /* the angle increases the haze for the transmitted half: shifting the
       view to 60 deg pushes the far colour further than the straight view */
    float s0_deg = 0.0f, s60_deg = 0.0f;
    check("shift_0_ok", haze_strength(&f, 800.0f, 0.0f, &s0_deg) == 0);
    check("shift_60_ok", haze_strength(&f, 800.0f, (float)(M_PI/3), &s60_deg) == 0);
    check("shift_grows_with_angle", s60_deg > s0_deg);

    /* the chromaticity shift at the canonical point */
    float sh[3];
    check("shift_ok", haze_shift(&f, 800.0f, (float)(M_PI/3), sh) == 0);
    check("shift_red", near(sh[0], 0.02517f, 2e-4f));
    check("shift_green", near(sh[1], -0.09274f, 3e-4f));
    check("shift_blue", near(sh[2], 0.06758f, 2e-4f));
    check("shift_sums_zero", near(sh[0] + sh[1] + sh[2], 0.0f, 1e-5f));
    float s60_str = 0.0f;
    haze_strength(&f, 800.0f, (float)(M_PI/3), &s60_str);
    check("shift_strength", near(s60_str, 0.11748f, 5e-4f));

    /* the refracted path makes a measurable difference: ignoring it
       understates the 60-degree shift by ~3.5%, and the 85-degree one
       by ~13% */
    Foliage flat_refr = f;
    flat_refr.ior = 1.0f;
    float sh_flat[3], sh_85[3], sh_85_flat[3];
    haze_shift(&flat_refr, 800.0f, (float)(M_PI/3), sh_flat);
    haze_shift(&f, 800.0f, (float)(M_PI*85.0/180.0), sh_85);
    haze_shift(&flat_refr, 800.0f, (float)(M_PI*85.0/180.0), sh_85_flat);
    float d60 = sqrtf((sh[0]-sh_flat[0])*(sh[0]-sh_flat[0])
                    + (sh[1]-sh_flat[1])*(sh[1]-sh_flat[1])
                    + (sh[2]-sh_flat[2])*(sh[2]-sh_flat[2]));
    float mag85 = sqrtf(sh_85[0]*sh_85[0] + sh_85[1]*sh_85[1] + sh_85[2]*sh_85[2]);
    check("refraction_matters_60deg", d60 / 0.11748f > 0.03f);
    check("refraction_matters_at_grazing",
          sqrtf((sh_85[0]-sh_85_flat[0])*(sh_85[0]-sh_85_flat[0])
              + (sh_85[1]-sh_85_flat[1])*(sh_85[1]-sh_85_flat[1])
              + (sh_85[2]-sh_85_flat[2])*(sh_85[2]-sh_85_flat[2])) / mag85 > 0.10f);

    /* monotone in distance: further is bluer, and it saturates at the air */
    float s_far = 0.0f, s_farther = 0.0f, s_huge = 0.0f;
    haze_strength(&f, 800.0f, 0.0f, &s_far);
    haze_strength(&f, 1600.0f, 0.0f, &s_farther);
    haze_strength(&f, 1.0e5f, 0.0f, &s_huge);
    check("more_distance_more_shift", s_farther > s_far);
    check("saturates", s_huge > s_farther);

    /* the transmitted half fades slower: with transmit = 0 the object is
       monochrome after a long distance, all that is left is airlight */
    Foliage opaque = f;
    opaque.transmit[0] = opaque.transmit[1] = opaque.transmit[2] = 0.0f;
    float op_far[3], op_huge[3];
    far_colour(&opaque, 800.0f, 0.0f, op_far);
    far_colour(&opaque, 20000.0f, 0.0f, op_huge);
    float ch_op[3], ch_air[3];
    chromaticity(op_huge, ch_op);
    float air_col[3] = { 0.0330447f, 0.05f, 0.0978608f };
    chromaticity(air_col, ch_air);
    check("opaque_becomes_airlight",
          near(ch_op[0], ch_air[0], 1e-3f) && near(ch_op[2], ch_air[2], 1e-3f));

    /* against the spectral integration, the 3-channel shift is within 10%
       of the reference over this range of distances and view angles */
    float worst = 0.0f;
    const float dists[6] = { 200.0f, 400.0f, 800.0f, 1600.0f, 3200.0f, 6000.0f };
    const float angs[5] = { 0.0f, 30.0f, 60.0f, 75.0f, 85.0f };
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 5; j++) {
            double e = ref_shift_error(&f, (double)dists[i],
                                       (double)angs[j] * M_PI / 180.0);
            if ((float)e > worst) worst = (float)e;
        }
    }
    printf("spectral_worst_error=%.6f\n", worst);
    check("within_ten_percent", worst < 0.10f);

    /* bad inputs */
    check("bad_ior", path_factor(0.5f, 0.9f, &k0) == -2);
    check("bad_theta", path_factor(-0.1f, 1.4f, &k0) == -3);
    check("bad_theta_half_pi", path_factor((float)(M_PI/2), 1.4f, &k0) == -4);
    check("bad_dist", far_colour(&f, -1.0f, 0.0f, c0) == -2);
    check("bad_xi", far_colour(&(Foliage){ {0,0,0}, {0,0,0}, 0.001f, 0.0f, 0.0f, 1.4f },
                              10.0f, 0.0f, c0) == -3);
    check("bad_shift_dist", haze_shift(&f, 0.0f, 0.0f, sh) == -2);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
