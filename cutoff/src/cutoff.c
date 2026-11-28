
/* cutoff: terrain-following far cutoff for the grass field.
   The boundary is a tilted plane in (distance, terrain height) space,
   not a fixed-distance ring, so it hides in the horizon band instead of
   turning into a sawtooth line over uneven terrain. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* Signed perpendicular distance (m) of a ground point to the cutoff plane.
   r   : horizontal distance from camera
   y   : terrain height relative to the camera, h - hc
   tau : plane tilt (rad). pi/2 = fixed distance, 0 = height contour,
         atan2(-hc, Db) = horizon ray that is horizontal on screen
   db  : flat-ground cutoff distance; the plane passes through (db, -hc)
   Grass keeps where q > 0 and ends where q < 0. */
static float cutoff_field(float r, float y, float tau, float db, float hc) {
    return (r - db) * sinf(tau) - (y + hc) * cosf(tau);
}

/* Horizontal cutoff distance at a point of relative terrain height y.
   Fails when tau is too shallow to invert (pure contour cutoff). */
static int cutoff_distance(float y, float tau, float db, float hc, float* out) {
    if (db <= 0.0f) return -1;
    if (fabsf(sinf(tau)) < 1.0e-4f) return -2;
    *out = db + (y + hc) / tanf(tau);
    return 0;
}

/* RMS screen jaggies (pixels) of a fixed-distance cutoff ring over terrain
   whose sampled height has standard deviation sigma_h. */
static int jagged_rms(float sigma_h, float db, float theta_px, float* out) {
    if (sigma_h < 0.0f || db <= 0.0f || theta_px <= 0.0f) return -1;
    *out = sigma_h / (theta_px * db);
    return 0;
}

/* Transition band width measured in terrain height (m).
   It must (a) cover one terrain step dh so a sample cannot stride over the
   whole band, and (b) keep the per-pixel coverage jump below eps_pp given a
   smoothstep ramp, whose steepest slope is 1.5 / width. */
static int transition_width(float dh, float db, float theta_px,
                            float eps_pp, float* out) {
    if (dh < 0.0f || db <= 0.0f || theta_px <= 0.0f || eps_pp <= 0.0f) return -1;
    float pixel_budget = 1.5f * theta_px * db / eps_pp;
    *out = fmaxf(dh, pixel_budget);
    return 0;
}

/* Horizontal span (m) of the band along a ground slope tan_alpha. */
static int band_span(float w_h, float tau, float tan_alpha, float* out) {
    if (w_h <= 0.0f) return -1;
    float denom = fabsf(tanf(tau) - tan_alpha);
    if (denom < 1.0e-4f) return -2;
    *out = w_h / denom;
    return 0;
}

/* Largest normalised coverage jump per pixel inside the band.
   coverage_b is the LOD-faded coverage at the boundary, 0..1. */
static int jump_per_pixel(float coverage_b, float w_h, float db,
                          float theta_px, float* out) {
    if (coverage_b < 0.0f || coverage_b > 1.0f || w_h <= 0.0f ||
        db <= 0.0f || theta_px <= 0.0f) return -1;
    *out = 1.5f * coverage_b * theta_px * db / w_h;
    return 0;
}

/* Grass weight: 1 well inside the field, 0 past the cutoff, smoothstep
   across a band of height-width w_h. */
static int grass_weight(float r, float y, float tau, float db, float hc,
                        float w_h, float* out) {
    if (w_h <= 0.0f || db <= 0.0f) return -1;
    float band_q = w_h * cosf(tau);
    if (band_q <= 0.0f) return -2;
    float t = 0.5f + cutoff_field(r, y, tau, db, hc) / band_q;
    t = fmaxf(0.0f, fminf(1.0f, t));
    *out = t * t * (3.0f - 2.0f * t);
    return 0;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* scene constants, matching density.c pixel_angle and a 2 m eye point */
    const float theta_px = 0.001f;   /* rad per pixel */
    const float db = 200.0f;         /* flat-ground cutoff, m */
    const float hc = 2.0f;           /* camera height, m */
    const float rho_full = 400.0f;   /* blades per m2 up close */
    const float coverage_b = 0.25f;  /* LOD-faded coverage at db */
    const float eps_pp = 0.05f;      /* acceptable coverage jump per pixel */
    const float tau = atan2f(-hc, db);            /* horizon-hugging tilt */
    const float rho_b = rho_full * coverage_b;    /* 100 blades/m2 */

    /* geometry of the plane */
    check("field_zero_on_flat_cutoff",
          fabsf(cutoff_field(db, -hc, tau, db, hc)) < 1.0e-4f);
    check("field_grass_side_near", cutoff_field(db * 0.5f, -hc, tau, db, hc) > 0.0f);
    check("field_empty_side_far", cutoff_field(db * 1.5f, -hc, tau, db, hc) < 0.0f);

    float rc = 0.0f;
    check("distance_ok", cutoff_distance(-hc, tau, db, hc, &rc) == 0);
    check("distance_flat_anchor", fabsf(rc - db) < 1.0e-3f);
    /* tau = pi/2 degenerates to the fixed-distance cutoff */
    check("fixed_distance_degenerate",
          cutoff_distance(30.0f, M_PI * 0.5f, db, hc, &rc) == 0 &&
          fabsf(rc - db) < 1.0e-3f);
    /* a ridge reaches the cutoff elevation sooner than the valley floor */
    float ridge = 0.0f, valley = 0.0f;
    cutoff_distance(5.0f, tau, db, hc, &ridge);
    cutoff_distance(-5.0f, tau, db, hc, &valley);
    check("ridge_cut_nearer", ridge < db && valley > db && ridge < valley);
    check("contour_tau_rejected",
          cutoff_distance(0.0f, 0.0f, db, hc, &rc) == -2);

    /* weight is a monotone smoothstep from 1 to 0.
       Use a steeper tilt here: at the shallow horizon tilt the flat-ground
       band stretches hundreds of metres, so a point at Db/2 is still inside
       it (a real property of the horizon cutoff, see README). */
    const float tau_steep = -0.35f;
    float w_near = 0.0f, w_mid = 0.0f, w_far = 0.0f;
    grass_weight(db * 0.5f, -hc, tau_steep, db, hc, 6.0f, &w_near);
    grass_weight(db, -hc, tau_steep, db, hc, 6.0f, &w_mid);
    grass_weight(db * 1.5f, -hc, tau_steep, db, hc, 6.0f, &w_far);
    check("weight_ends", w_near == 1.0f && w_far == 0.0f);
    check("weight_mid_half", fabsf(w_mid - 0.5f) < 1.0e-5f);
    check("weight_monotone", w_near > w_mid && w_mid > w_far);
    check("bad_weight_args",
          grass_weight(db, -hc, tau_steep, db, hc, 0.0f, &w_mid) == -1);

    /* three terrain tiers: rms height, sample step, slope tan(alpha) */
    struct { const char* name; float sigma_h; float dh; float tan_a; } tiers[3] = {
        { "flat",     1.0f,  0.5f, 0.00f },
        { "rolling",  8.0f,  4.0f, 0.15f },
        { "mountain", 25.0f, 12.0f, 0.45f },
    };

    printf("\n"
           "%-9s %8s %8s %9s %8s %9s %10s %9s\n",
           "terrain", "jag_rms", "jag_pk", "width_h", "span_r",
           "jump_pp", "jump_bpm2", "hard_pp");
    for (int i = 0; i < 3; i++) {
        float jag = 0.0f, w_h = 0.0f, span = 0.0f, jump = 0.0f;
        jagged_rms(tiers[i].sigma_h, db, theta_px, &jag);
        transition_width(tiers[i].dh, db, theta_px, eps_pp, &w_h);
        band_span(w_h, tau, tiers[i].tan_a, &span);
        jump_per_pixel(coverage_b, w_h, db, theta_px, &jump);
        printf("%-9s %7.1fpx %7.1fpx %8.2fm %7.1fm %8.3f%% %9.2f %8.1f%%\n",
               tiers[i].name, jag, 3.0f * jag, w_h, span,
               100.0f * jump, rho_b * jump, 100.0f * coverage_b);
    }

    /* fixed-distance jaggies: sigma / (theta * db) */
    float jag = 0.0f;
    jagged_rms(1.0f, db, theta_px, &jag);
    check("jag_flat_value", fabsf(jag - 5.0f) < 1.0e-4f);
    jagged_rms(25.0f, db, theta_px, &jag);
    check("jag_mountain_value", fabsf(jag - 125.0f) < 1.0e-3f);
    check("bad_jag_args", jagged_rms(-1.0f, db, theta_px, &jag) == -1);

    /* width = max(terrain step, 1.5 * theta * db / eps) = max(dh, 6 m) */
    float w_h = 0.0f;
    transition_width(0.5f, db, theta_px, eps_pp, &w_h);
    check("width_budget_driven", fabsf(w_h - 6.0f) < 1.0e-4f);
    transition_width(12.0f, db, theta_px, eps_pp, &w_h);
    check("width_step_driven", fabsf(w_h - 12.0f) < 1.0e-4f);
    check("bad_width_args",
          transition_width(1.0f, db, theta_px, 0.0f, &w_h) == -1);

    /* banded jump never exceeds the accepted per-pixel budget */
    float jump = 0.0f;
    jump_per_pixel(coverage_b, 6.0f, db, theta_px, &jump);
    check("jump_within_budget", jump <= eps_pp && fabsf(jump - 0.0125f) < 1.0e-5f);
    jump_per_pixel(coverage_b, 12.0f, db, theta_px, &jump);
    check("jump_wider_band_smaller", fabsf(jump - 0.00625f) < 1.0e-6f);
    check("bad_jump_args",
          jump_per_pixel(2.0f, 6.0f, db, theta_px, &jump) == -1);

    float span = 0.0f;
    band_span(6.0f, tau, 0.0f, &span);
    check("span_flat_value", fabsf(span - 600.0f) < 0.5f);
    band_span(12.0f, tau, 0.45f, &span);
    check("span_mountain_value", fabsf(span - 26.1f) < 0.2f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
