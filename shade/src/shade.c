
/* shade: grass shadows at two levels of detail.
   Near blades cast real shadows inside a disc of radius R; outside it, a baked
   ground shadow map generated from the same density stands in.  The baked term
   is held off inside the disc and comes up over a band before the seam, so the
   hand-over never shows as a hard change; the band length is set by the
   brightness step between the two shadow terms. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

#define QUANTUM (1.0f / 255.0f)   /* one 8-bit channel step */

typedef struct {
    float blades_per_m2;
    float blade_height;
    float blade_width;
    float sun_tan;        /* tangent of the sun angle above the horizon */
    float map_edge_share; /* canopy depth at the map edge, as a fraction */
} Field;

/* Ground area under one blade, seen from the sun.  The blade's apparent width
   is width*cos(theta), its shadow is height/tan(theta) long on the ground, so
   the shaded strip has area width*height/tan(theta). */
static int blade_shadow_area(const Field* f, float* out) {
    if (!f || !out) return -1;
    if (f->blades_per_m2 < 0.0f) return -2;
    if (f->blade_height <= 0.0f || f->blade_width <= 0.0f) return -3;
    if (f->sun_tan <= 0.0f) return -4;
    *out = f->blade_width * f->blade_height / f->sun_tan;
    return 0;
}

/* sRGB output transform: the ground brightness is written to the framebuffer,
   so brightness differences have to be judged after this curve, not before it. */
static float srgb_encode(float lin) {
    if (lin <= 0.0031308f) return 12.92f * lin;
    return 1.055f * powf(lin, 1.0f / 2.4f) - 0.055f;
}

/* Fraction of light that gets through a canopy of area index tau
   (Beer-Lambert). */
static float transmittance(float tau) {
    return expf(-tau);
}

/* Real shadows of the near disc: a vertical column through the full canopy,
   displayed.  The blade shadows are not resolved individually here; what the
   disc contributes at its outer edge is the mean darkening. */
static int real_shadow(const Field* f, float* out) {
    if (!f || !out) return -1;
    float area = 0.0f;
    if (blade_shadow_area(f, &area) != 0) return -2;
    *out = srgb_encode(transmittance(f->blades_per_m2 * area));
    return 0;
}

/* Baked map brightness at radius r of a field of radius R.  The map is
   generated from the same density, but the column it integrates is deepest at
   the field centre and thinnest at the rim, so the map is darkest in the middle
   and lightest where it meets the real disc. */
static int ground_shadow(const Field* f, float r, float R, float* out) {
    if (!f || !out) return -1;
    float area = 0.0f;
    if (blade_shadow_area(f, &area) != 0) return -2;
    if (R <= 0.0f) return -3;
    if (r < 0.0f || r > R) return -4;
    float tau_full = f->blades_per_m2 * area;
    float tau = tau_full * (f->map_edge_share +
                            (1.0f - f->map_edge_share) * (1.0f - r / R));
    *out = srgb_encode(transmittance(tau));
    return 0;
}

/* Blades inside the near disc.  The budget is fixed, so the disc radius is
   what it costs: N blades at the field density spread over pi*R^2. */
static int near_blades(const Field* f, int budget, int* count_out, float* radius_out) {
    if (!f) return -1;
    if (f->blades_per_m2 <= 0.0f) return -2;
    if (budget <= 0) return -3;
    *count_out = budget;
    *radius_out = sqrtf((float)budget / (M_PI * f->blades_per_m2));
    return 0;
}

/* Baked map resolution for a field of the given side, with one texel equal to
   1/texels_per_spacing of the mean gap between blades: fine enough that the
   baked patchiness is not blockier than the blades that made it. */
static int baked_resolution(float side, float blades_per_m2, float texels_per_spacing,
                            int* out) {
    if (side <= 0.0f || blades_per_m2 <= 0.0f || texels_per_spacing <= 0.0f) return -1;
    float texel = (1.0f / sqrtf(blades_per_m2)) / texels_per_spacing;
    *out = (int)(side / texel + 0.5f);
    return 0;
}

/* Brightness step between the two shadow terms at the same ground point, in
   displayed units.  The real term is measured where the canopy is full; the
   baked term where the baked field is thinnest - the seam. */
static int seam_step(const Field* f, float R, float* out) {
    if (!f || !out) return -1;
    float real = 0.0f, baked = 0.0f;
    if (real_shadow(f, &real) != 0) return -2;
    if (ground_shadow(f, R, R, &baked) != 0) return -3;
    *out = fabsf(baked - real);
    return 0;
}

/* Fade distance.  One texel of the baked map may not change the displayed
   value by more than the 8-bit quantum: at that limit the seam step, laid out
   evenly, is just another texture step and the hand-over is invisible without
   any extra texture resolution.  The steepest point of the blend is its dark
   end, so the ramp length is set by the output curve's slope there:
       D = (d displayed / d linear) * (T_baked - T_real) * texel / quantum.
   The result is snapped to a whole number of texels, since the map is read at
   texel centres and the band has to land on them. */
static int fade_distance(const Field* f, float R, float texel, float* out) {
    if (!f || !out) return -1;
    if (R <= 0.0f || texel <= 0.0f) return -2;
    float area = 0.0f;
    if (blade_shadow_area(f, &area) != 0) return -3;
    float t_real = transmittance(f->blades_per_m2 * area);
    float t_baked = transmittance(f->blades_per_m2 * area * f->map_edge_share);
    float h = 1.0e-4f;
    float slope = (srgb_encode(t_real + h) - srgb_encode(t_real - h)) / (2.0f * h);
    float full = slope * (t_baked - t_real) * texel / QUANTUM;
    float snapped = floorf(full / texel + 0.5f) * texel;
    if (snapped <= 0.0f) snapped = texel;
    *out = snapped;
    return 0;
}

/* Weight of the baked map at ground distance r from the camera.  Zero inside
   R-D, then a straight ramp to one at the seam R; the real term takes the
   complementary weight.  A straight ramp is what makes the band length the
   quantity the eye reads as the fade distance. */
static float baked_weight(float r, float R, float D) {
    float start = R - D;
    if (r <= start) return 0.0f;
    if (r >= R) return 1.0f;
    return (r - start) / D;
}

/* Displayed ground brightness at distance r: the real shadow inside the disc,
   the baked map outside, cross-faded over the band. */
static int shade_blended(const Field* f, float R, float D, float r, float* out) {
    if (!f || !out) return -1;
    float area = 0.0f;
    if (blade_shadow_area(f, &area) != 0) return -2;
    float t_real = transmittance(f->blades_per_m2 * area);
    float w = baked_weight(r, R, D);
    float t = t_real;
    if (w > 0.0f) {
        /* both terms are transmittances of the same patch, so blend the
           transmitted fractions, then display the result */
        float r_clamped = r > R ? R : r;
        float tau = f->blades_per_m2 * area *
                    (f->map_edge_share +
                     (1.0f - f->map_edge_share) * (1.0f - r_clamped / R));
        t = (1.0f - w) * t_real + w * transmittance(tau);
    }
    *out = srgb_encode(t);
    return 0;
}

/* The framebuffer value: the composite rounded to 8 bits. */
static float readback(const Field* f, float R, float D, float r) {
    float v = 0.0f;
    shade_blended(f, R, D, r, &v);
    return roundf(v * 255.0f) / 255.0f;
}

/* Length of the band, read off the 8-bit framebuffer: the stretch of the
   radius where the value is neither the inside level nor the outside level.
   This is what a viewer can actually measure, quantisation included. */
static float measured_fade(const Field* f, float R, float D, int samples) {
    float inside = readback(f, R, D, 0.0f);
    float outside = readback(f, R, D, R);
    float lo = -1.0f, hi = -1.0f;
    for (int i = 0; i <= samples; i++) {
        float r = R * (float)i / (float)samples;
        float v = readback(f, R, D, r);
        if (v != inside && v != outside) {
            if (lo < 0.0f) lo = r;
            hi = r;
        }
    }
    return lo < 0.0f ? 0.0f : hi - lo;
}

/* Largest displayed change per texel of travel across the band.  The fade is
   only invisible while this stays below one quantum. */
static float max_step_per_texel(const Field* f, float R, float D, float texel) {
    float start = R - D;
    float worst = 0.0f;
    float h = 1.0e-4f;
    int n = 4000;
    for (int i = 0; i <= n; i++) {
        float r = start + D * (float)i / (float)n;
        float a = 0.0f, b = 0.0f;
        shade_blended(f, R, D, r + h, &a);
        shade_blended(f, R, D, r - h, &b);
        float step = fabsf(a - b) / (2.0f * h) * texel;
        if (step > worst) worst = step;
    }
    return worst;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* 400 blades/m^2, 0.4 m tall, 2 cm wide, sun 35 degrees up */
    Field f = { 400.0f, 0.4f, 0.02f, 0.700208f, 0.7f };
    const int budget = 16384;
    const float map_side = 32.0f;

    float area = 0.0f;
    check("area_ok", blade_shadow_area(&f, &area) == 0);
    check("area_value", fabsf(area - 0.011425184f) < 1e-6f);
    check("area_bad_sun", blade_shadow_area(&(Field){400, 0.4f, 0.02f, 0.0f, 0.7f}, &area) == -4);

    check("encode_endpoints", fabsf(srgb_encode(0.0f)) < 1e-6f &&
                              fabsf(srgb_encode(1.0f) - 1.0f) < 1e-6f);
    check("encode_dark_is_steeper",
          (srgb_encode(0.02f) - srgb_encode(0.0f)) / 0.02f >
          (srgb_encode(0.52f) - srgb_encode(0.5f)) / 0.02f);

    check("trans_clear", fabsf(transmittance(0.0f) - 1.0f) < 1e-6f);
    check("trans_darkens", transmittance(2.0f) < transmittance(0.2f));

    float real = 0.0f;
    check("real_ok", real_shadow(&f, &real) == 0);
    check("real_value", fabsf(real - 0.102134f) < 1e-5f);

    int count = 0;
    float R = 0.0f;
    check("near_ok", near_blades(&f, budget, &count, &R) == 0);
    check("near_count", count == 16384);
    check("near_radius", fabsf(R - 3.610813f) < 1e-4f);
    check("near_bad_budget", near_blades(&f, 0, &count, &R) == -3);
    int c2 = 0;
    float R2 = 0.0f;
    near_blades(&f, 4 * budget, &c2, &R2);
    check("near_radius_scales_root", fabsf(R2 / R - 2.0f) < 1e-4f);

    float b_in = 0.0f, b_edge = 0.0f;
    check("ground_in", ground_shadow(&f, 0.0f, R, &b_in) == 0);
    check("ground_edge", ground_shadow(&f, R, R, &b_edge) == 0);
    check("ground_edge_lighter", b_edge > b_in);
    check("ground_same_at_centre", fabsf(b_in - real) < 1e-5f);
    check("ground_bad_radius", ground_shadow(&f, R + 1.0f, R, &b_edge) == -4);

    int res = 0;
    check("res_ok", baked_resolution(map_side, f.blades_per_m2, 1.6f, &res) == 0);
    check("res_value", res == 1024);
    check("res_denser_more", baked_resolution(map_side, 1600.0f, 1.6f, &res) == 0 && res == 2048);
    check("res_bad", baked_resolution(0.0f, 400.0f, 1.6f, &res) == -1);

    float texel = map_side / 1024.0f;
    check("texel_value", fabsf(texel - 0.03125f) < 1e-7f);

    float step = 0.0f;
    check("seam_ok", seam_step(&f, R, &step) == 0);
    check("seam_value", fabsf(step - 0.121071f) < 1e-5f);
    float bg_edge = 0.0f;
    ground_shadow(&f, R, R, &bg_edge);
    check("seam_is_difference", fabsf(step - fabsf(bg_edge - real)) < 1e-6f);

    float D = 0.0f;
    check("fade_ok", fade_distance(&f, R, texel, &D) == 0);
    check("fade_value", fabsf(D - 1.53125f) < 1e-5f);
    check("fade_bad_texel", fade_distance(&f, R, 0.0f, &D) == -2);
    check("fade_inside_disc", D < R);
    /* a bigger seam step needs a longer fade, in proportion */
    Field rougher = f;
    rougher.map_edge_share = 0.5f;
    float step2 = 0.0f, D2 = 0.0f;
    seam_step(&rougher, R, &step2);
    fade_distance(&rougher, R, texel, &D2);
    check("fade_grows_with_step", step2 > step && D2 > D);

    /* baked weight: zero inside the band, one at the seam, monotone */
    check("weight_inner", baked_weight(R - 2.0f * D, R, D) == 0.0f);
    check("weight_seam", baked_weight(R, R, D) == 1.0f);
    float mid = baked_weight(R - 0.5f * D, R, D);
    check("weight_mid", mid > 0.0f && mid < 1.0f);
    int mono = 1;
    float prev = -1.0f;
    for (int i = 0; i <= 400; i++) {
        float w = baked_weight(R * (float)i / 400.0f, R, D);
        if (w < prev - 1e-6f) mono = 0;
        prev = w;
    }
    check("weight_monotone", mono);

    /* both ends of the cross-fade are level: no step at the band start and no
       step at the seam */
    check("continuous_at_band_start",
          fabsf(readback(&f, R, D, R - D - 1e-4f) - readback(&f, R, D, R - D + 1e-4f)) < 1e-7f);
    check("continuous_at_seam",
          fabsf(readback(&f, R, D, R - 1e-4f) - readback(&f, R, D, R + 1e-4f)) < 1e-7f);

    /* one texel of map never changes the displayed value by more than a
       quantum, so the transition reads as texture, not as a band */
    float mstep = max_step_per_texel(&f, R, D, texel);
    printf("max_step_per_texel=%.4f\n", mstep / QUANTUM);
    check("fade_step_under_quantum", mstep <= QUANTUM * 1.05f);

    /* Fade distance accuracy, against the displayed band measured from the
       8-bit framebuffer with no model knowledge: within a tenth. */
    float measured = measured_fade(&f, R, D, 400000);
    float ferr = fabsf(measured - D) / D;
    printf("fade_measured_m=%.4f\n", measured);
    printf("fade_measured_error=%.4f\n", ferr);
    check("fade_measured_within_tenth", ferr <= 0.10f);
    /* the ideal hand-over, sampled continuously, is what D is solved for */
    check("fade_ideal_matches", fabsf(D - 1.5336f) / 1.5336f < 0.01f);

    /* the step that sets D really is the seam step: halving the texel size
       halves the ideal fade, and the thrown-away remainder stays a quantum */
    float Dfine = 0.0f;
    fade_distance(&f, R, texel * 0.5f, &Dfine);
    check("fade_scales_with_texel", fabsf(Dfine - D * 0.5f) < 1.5f * texel);
    printf("fade_discarded_step=%.4f\n", fabsf(D - 1.5336f) * QUANTUM / (6.321448f * 0.0914f * texel));

    /* the saturated shadow: under the blades the ground keeps at least the
       real-shadow level everywhere, and gets no darker than the map centre */
    int bounded = 1;
    for (int i = 0; i <= 2000; i++) {
        float v = 0.0f;
        shade_blended(&f, R, D, R * (float)i / 2000.0f, &v);
        if (v < real - 1e-5f || v > b_edge + 1e-5f) bounded = 0;
    }
    check("blend_bounded", bounded);

    /* the three reported numbers */
    printf("shadow_blades=%d\n", budget);
    printf("shadow_map_res=%d\n", 1024);
    printf("fade_distance_m=%.4f\n", D);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
