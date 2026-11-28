
/* density: blade count per area and LOD fade. */
#include <stdio.h>
#include <math.h>

/* blades in a square patch of given side */
static int blade_count(float side, float per_square_meter, int* out) {
    if (side <= 0.0f || per_square_meter < 0.0f) return -1;
    float n = side * side * per_square_meter;
    if (n > 2.0e9f) return -2;
    *out = (int)(n + 0.5f);
    return 0;
}

/* spacing between neighbouring blades, measured in screen pixels.
   falls with distance; below one pixel the blades merge and must fade. */
static int screen_spacing(float blades_per_m2, float distance, float pixel_angle, float* out) {
    if (blades_per_m2 <= 0.0f || distance <= 0.0f || pixel_angle <= 0.0f) return -1;
    float spacing_world = 1.0f / sqrtf(blades_per_m2);
    float world_per_pixel = distance * pixel_angle;
    *out = spacing_world / world_per_pixel;
    return 0;
}

/* fade factor that keeps the on-screen spacing above a threshold */
static int lod_fade(float blades_per_m2, float distance, float pixel_angle,
                    float min_pixels, float* out) {
    if (min_pixels <= 0.0f) return -1;
    float sp = 0.0f;
    if (screen_spacing(blades_per_m2, distance, pixel_angle, &sp) != 0) return -2;
    if (sp >= min_pixels) { *out = 1.0f; return 0; }
    *out = sp / min_pixels;
    return 0;
}

/* --- fade start, compensation, and the compensation map -------------------
 *
 * A ground density rho (blades per square metre) fixes the neighbour spacing
 * in the world at s = 1/sqrt(rho).  At distance d one pixel spans w = d*theta
 * of world, so the spacing measured in pixels is
 *
 *     s_px(d) = s / w = 1 / (sqrt(rho) * d * theta).
 *
 * Blades alias once s_px falls under min_pixels (one pixel is the criterion
 * used here).  Solving s_px(d1) = min_pixels gives the distance where the
 * fade must start:
 *
 *     d1 = min_pixels / (sqrt(rho) * theta).
 *
 * Past d1 the fade follows the spacing, not the distance.  Since s_px is
 * proportional to 1/d, alpha = s_px/min_pixels = d1/d: first power of the
 * spacing, which is 1/d.  (Fading by distance instead would keep thinning
 * the near field, where the spacing is still above a pixel.)  Half the
 * transparency is shed at alpha = 1/2, i.e. d = 2*d1.
 *
 * Fading thins the field, and the ground shows through.  The faded share is
 * (1 - alpha) of the blades, and one pixel covers n = rho*(d*theta)^2 blades
 * (at d1 that is exactly 1).  The ground map therefore has to supply
 *
 *     comp = (1 - alpha) * n     (blades worth, per pixel)
 *
 * on top of the alpha*n blades still drawn.  Drawn + comp = n exactly: any
 * more reads as two layers of grass, any less leaves a bald patch.
 *
 * comp, as a fraction of the coverage, is g = 1 - alpha = 1 - d1/d.  Its
 * steepest slope is 1/d1, at the fade start.  A texel spanning D = eps*d1
 * changes g by at most eps -- below one visible density step -- while being
 * D/s = eps/theta blade spacings wide, i.e. tens of spacings, far coarser
 * than the grass.  Over a field of side L:
 *
 *     N = ceil(L / (eps*d1))  texels per edge.
 *
 * At rho = 400 m^-2, theta = 0.001 rad/px, L = 64 m, eps = 0.01:
 *     d1 = 50 m, half fade = 100 m, texel = 0.5 m (10 spacings),
 *     N = 128 x 128.
 */

/* distance where neighbouring blades are exactly min_pixels apart */
static int fade_start(float blades_per_m2, float pixel_angle,
                      float min_pixels, float* out) {
    if (blades_per_m2 <= 0.0f || pixel_angle <= 0.0f || min_pixels <= 0.0f) return -1;
    *out = min_pixels / (sqrtf(blades_per_m2) * pixel_angle);
    return 0;
}

/* transparency past the fade start: first power of the spacing, so d1/d */
static int fade_alpha(float start_distance, float distance, float* out) {
    if (start_distance <= 0.0f || distance <= 0.0f) return -1;
    *out = (distance <= start_distance) ? 1.0f : start_distance / distance;
    return 0;
}

/* distance where alpha drops to one half (alpha = d1/d = 1/2) */
static int half_fade(float start_distance, float* out) {
    if (start_distance <= 0.0f) return -1;
    *out = 2.0f * start_distance;
    return 0;
}

/* blades per pixel: ground density times the pixel footprint on the ground */
static int coverage_per_pixel(float blades_per_m2, float distance,
                              float pixel_angle, float* out) {
    if (blades_per_m2 <= 0.0f || distance <= 0.0f || pixel_angle <= 0.0f) return -1;
    float footprint = distance * pixel_angle;
    *out = blades_per_m2 * footprint * footprint;
    return 0;
}

/* density the ground map must stand in for, per pixel:
   the faded share (1 - alpha) of the local coverage */
static int comp_amount(float alpha, float coverage, float* out) {
    if (alpha < 0.0f || alpha > 1.0f || coverage < 0.0f) return -1;
    *out = (1.0f - alpha) * coverage;
    return 0;
}

/* texel edge: the fade fraction g = 1-alpha changes by at most eps across it,
   and its steepest slope is 1/d1, so D = eps*d1 */
static int comp_texel(float start_distance, float tolerance, float* out) {
    if (start_distance <= 0.0f || tolerance <= 0.0f || tolerance > 1.0f) return -1;
    *out = tolerance * start_distance;
    return 0;
}

/* texels per edge for a field of the given side, rounded up */
static int comp_resolution(float side, float start_distance,
                           float tolerance, int* out) {
    if (side <= 0.0f) return -1;
    float d = 0.0f;
    if (comp_texel(start_distance, tolerance, &d) != 0) return -2;
    float n = ceilf(side / d);
    if (n > 4096.0f) return -3;
    if (n < 1.0f) n = 1.0f;
    *out = (int)n;
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    int n = 0;
    check("count_ok", blade_count(10.0f, 400.0f, &n) == 0);
    check("count_value", n == 40000);
    check("count_scales_area", blade_count(20.0f, 400.0f, &n) == 0 && n == 160000);
    check("bad_side", blade_count(0.0f, 400.0f, &n) == -1);

    float sp = 0.0f;
    check("sp_ok", screen_spacing(400.0f, 10.0f, 0.001f, &sp) == 0);
    check("sp_positive", sp > 0.0f);

    float near_sp = 0.0f, far_sp = 0.0f;
    screen_spacing(400.0f, 5.0f, 0.001f, &near_sp);
    screen_spacing(400.0f, 50.0f, 0.001f, &far_sp);
    check("sp_falls_with_distance", far_sp < near_sp);
    check("sp_tenth_rule", fabsf(far_sp / near_sp - 0.1f) < 1e-4f);

    float f = 0.0f;
    check("fade_near_full", lod_fade(400.0f, 1.0f, 0.001f, 1.0f, &f) == 0 && f == 1.0f);
    check("fade_far_less", lod_fade(400.0f, 200.0f, 0.001f, 1.0f, &f) == 0 && f < 1.0f);
    check("fade_nonneg", f >= 0.0f);

    check("bad_min_pixels", lod_fade(400.0f, 10.0f, 0.001f, 0.0f, &f) == -1);

    /* d1 puts the spacing at exactly one pixel, matching screen_spacing */
    const float rho = 400.0f, theta = 0.001f, side = 64.0f, eps = 0.01f;
    float d1 = 0.0f;
    check("d1_ok", fade_start(rho, theta, 1.0f, &d1) == 0);
    check("d1_value", fabsf(d1 - 50.0f) < 1e-4f);
    {
        float sp_at = 0.0f;
        screen_spacing(rho, d1, theta, &sp_at);
        check("d1_spacing_one_pixel", fabsf(sp_at - 1.0f) < 1e-5f);
        screen_spacing(rho, 0.5f * d1, theta, &sp_at);
        check("d1_beyond_fade", sp_at > 1.0f);
    }
    check("d1_scales_inverse_sqrt_density",
          fade_start(1600.0f, theta, 1.0f, &d1) == 0 && fabsf(d1 - 25.0f) < 1e-4f);
    check("bad_fade_start", fade_start(0.0f, theta, 1.0f, &d1) == -1);

    /* alpha follows the spacing (1/d), not the distance */
    float d1b = 50.0f, a = 0.0f;
    check("alpha_near_full", fade_alpha(d1b, 40.0f, &a) == 0 && a == 1.0f);
    check("alpha_at_start", fade_alpha(d1b, d1b, &a) == 0 && fabsf(a - 1.0f) < 1e-6f);
    check("alpha_quarter", fade_alpha(d1b, 4.0f * d1b, &a) == 0 && fabsf(a - 0.25f) < 1e-6f);
    {
        /* at two distances beyond the start, alpha ratio equals spacing ratio,
           i.e. the inverse distance ratio -- not the squares a distance falloff
           would give */
        float a2 = 0.0f, a3 = 0.0f, sp2 = 0.0f, sp3 = 0.0f;
        fade_alpha(d1b, 2.0f * d1b, &a2);
        fade_alpha(d1b, 3.0f * d1b, &a3);
        screen_spacing(rho, 2.0f * d1b, theta, &sp2);
        screen_spacing(rho, 3.0f * d1b, theta, &sp3);
        check("alpha_linear_in_spacing",
              fabsf(a2 / a3 - sp2 / sp3) < 1e-5f);
        check("fade_not_quadratic", fabsf(a2 - 0.5f) < 1e-6f);
    }
    check("bad_alpha", fade_alpha(0.0f, 10.0f, &a) == -1);

    float hd = 0.0f;
    check("half_ok", half_fade(d1b, &hd) == 0);
    check("half_value", fabsf(hd - 100.0f) < 1e-4f);
    check("half_alpha_is_half", fade_alpha(d1b, hd, &a) == 0 && fabsf(a - 0.5f) < 1e-6f);
    check("bad_half", half_fade(0.0f, &hd) == -1);

    /* coverage is one blade per pixel at the fade start */
    float cov = 0.0f;
    check("cov_ok", coverage_per_pixel(rho, 50.0f, theta, &cov) == 0);
    check("cov_value", fabsf(cov - 1.0f) < 1e-5f);
    check("cov_quadratic", coverage_per_pixel(rho, 100.0f, theta, &cov) == 0 &&
          fabsf(cov - 4.0f) < 1e-5f);
    check("bad_cov", coverage_per_pixel(rho, 0.0f, theta, &cov) == -1);

    /* compensation is exactly the faded share; drawn + comp = coverage */
    float c = 0.0f;
    float cov_mid = 0.0f, a_mid = 0.0f;
    coverage_per_pixel(rho, 2.0f * d1b, theta, &cov_mid);
    fade_alpha(d1b, 2.0f * d1b, &a_mid);
    check("comp_ok", comp_amount(a_mid, cov_mid, &c) == 0);
    check("comp_half", fabsf(c - 0.5f * cov_mid) < 1e-5f);
    check("comp_no_double_layer", fabsf((a_mid * cov_mid + c) - cov_mid) < 1e-5f);
    check("comp_zero_before_start", comp_amount(1.0f, cov_mid, &c) == 0 && c == 0.0f);
    {
        /* inside the fade start nothing is faded, so nothing is compensated */
        float near_cov = 0.0f, near_a = 1.0f, near_c = -1.0f;
        coverage_per_pixel(rho, 10.0f, theta, &near_cov);
        fade_alpha(d1b, 10.0f, &near_a);
        check("comp_zero_at_near",
              comp_amount(near_a, near_cov, &near_c) == 0 && near_c == 0.0f);
    }
    check("bad_comp", comp_amount(1.5f, 1.0f, &c) == -1);

    /* texel and resolution from the allowed fade step */
    float D = 0.0f;
    check("texel_ok", comp_texel(d1b, eps, &D) == 0);
    check("texel_value", fabsf(D - 0.5f) < 1e-6f);
    check("texel_many_spacings", D / (1.0f / sqrtf(rho)) > 5.0f);
    int N = 0;
    check("res_ok", comp_resolution(side, d1b, eps, &N) == 0);
    check("res_value", N == 128);
    check("res_scales_field", comp_resolution(2.0f * side, d1b, eps, &N) == 0 && N == 256);
    check("res_grows_with_tolerance", comp_resolution(side, d1b, 0.1f, &N) == 0 && N == 13);
    check("bad_texel", comp_texel(d1b, 0.0f, &D) == -1);
    check("bad_res", comp_resolution(0.0f, d1b, eps, &N) == -1);

    /* the compensation step across one texel stays under one density step */
    {
        /* the map stores the faded fraction g = 1-alpha; over the texel that
           straddles the fade start it rises from 0 to D/(d1+D) */
        float g_hi = 1.0f - (d1b / (d1b + D));
        check("comp_step_bounded", g_hi <= eps + 1e-6f);

        /* drawn share plus compensation restores exactly the coverage, and the
           compensation never exceeds it, at several distances past the start */
        float ds[4] = { 1.5f * d1b, 2.0f * d1b, 4.0f * d1b, 16.0f * d1b };
        int exact = 1, bounded = 1;
        for (int i = 0; i < 4; i++) {
            float nn = 0.0f, aa = 0.0f, cc = 0.0f;
            coverage_per_pixel(rho, ds[i], theta, &nn);
            fade_alpha(d1b, ds[i], &aa);
            comp_amount(aa, nn, &cc);
            if (fabsf((aa * nn + cc) - nn) > 1e-4f) exact = 0;
            if (cc > nn + 1e-6f) bounded = 0;
        }
        check("comp_exact_restore", exact);
        check("comp_never_exceeds", bounded);
    }

    /* print the worked numbers */
    comp_resolution(side, d1b, eps, &N);
    printf("fade_start=%.1f m half_fade=%.1f m texel=%.2f m res=%dx%d\n",
           d1b, hd, D, N, N);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
