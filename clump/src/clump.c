
/* clump: light inside a grass clump.
 *
 * The interior is darker than the outside because the outer leaves stand
 * between the light and the inner ones (self-occlusion), not because of the
 * light angle.  With depth z measured inward from the clump surface and a
 * volumetric leaf-area density rho_L (m^2 leaf per m^3), the direct beam is
 * extinguished at the Beer-Lambert rate
 *
 *     k      = G * rho_L                         [1/m]
 *     D(z)   = exp(-k z)                          direct (occluded) term
 *     lambda_o = 1/k                              occlusion length
 *
 * which is wavelength-independent: the outer leaves block every colour alike.
 *
 * But the interior is not black.  A leaf also passes a fraction tau(lambda)
 * of the light that hits it forward, and the flux that has crossed a leaf is
 * only removed at the rate k*(1 - tau) instead of k.  Solving the two-stream
 * balance
 *
 *     dF/dz = -k (1 - tau) F ,   F(0) = 1
 *
 * gives the forward flux and the transmission length
 *
 *     F(z)        = exp(-z / lambda_t)
 *     lambda_t(l) = lambda_o / (1 - tau(l))
 *
 * so the transmission term dies away slower than the occlusion term by the
 * factor 1/(1 - tau).  At the reference blade tau(550) = 0.57 and
 * tau(660) = tau(440) = 0.13, so green keeps a length 2.3x the occlusion
 * length while red and blue keep 1.15x.  Deeper in, the two terms' ratio
 *
 *     T/D = F(z)/D(z) - 1 = exp(z * tau / lambda_o) - 1
 *
 * grows with depth, and because tau is large only in the green the deep
 * colour goes green, not black.
 *
 * The darkening is finally gated by clump density.  A sparse clump casts no
 * self-shadow, so shading it by depth alone looks dirty.  The gate is the
 * probability that a path to the clump centre is intercepted at all,
 *
 *     m(rho_L) = 1 - exp(-G rho_L R)             R = clump radius
 *     shade(z,l,rho_L) = 1 - m(rho_L) * (1 - F(z,l))
 *
 * so m -> 0 at low density (no darkening) and m -> 1 at high density
 * (the full depth profile).  The density threshold is where the centre is
 * half-shaded, m = 1/2:
 *
 *     rho_th = ln(2) / (G R)
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979
#endif

/* mean projected leaf area per unit leaf area, isotropic leaf normals */
#define G_LEAF 0.5

/* ---- leaf optics: absorption spectrum -> forward transmittance ---- */

/* chlorophyll Soret (440 nm) and Q (660 nm) bands on a broadband base,
   per mm of blade. */
#define A_BASE 5.5
#define A_BLUE 13.0
#define A_RED  13.0
#define W_BLUE 35.0
#define W_RED  55.0
#define LAM_BLUE 440.0
#define LAM_RED  660.0

/* broadband leaf reflection and the share of it sent forward; the rest of
   the reflected light leaves the canopy upward and does not help the
   interior. */
#define R_BASE 0.06
#define R_GREEN 0.10
#define W_REFL 60.0
#define LAM_REFL 550.0
#define FORWARD_SHARE 0.40

/* reference thin grass blade */
#define BLADE_MM 0.12

static double gauss2(double x, double mu, double s) {
    double d = (x - mu) / s;
    return exp(-d * d);
}

/* absorption coefficient a(lambda) in 1/mm */
static double leaf_absorption(double lambda) {
    return A_BASE
         + A_BLUE * gauss2(lambda, LAM_BLUE, W_BLUE)
         + A_RED  * gauss2(lambda, LAM_RED,  W_RED);
}

/* leaf reflectance (diffuse, both sides of the blade) */
static double leaf_reflectance(double lambda) {
    return R_BASE + R_GREEN * gauss2(lambda, LAM_REFL, W_REFL);
}

/* fraction of intercepted light that continues forward: internal
   transmittance through the blade plus the forward share of reflectance */
static double leaf_tau(double lambda) {
    double t = exp(-leaf_absorption(lambda) * BLADE_MM);
    double tau = t + FORWARD_SHARE * leaf_reflectance(lambda);
    if (tau > 0.95) tau = 0.95;
    if (tau < 0.0) tau = 0.0;
    return tau;
}

/* ---- clump geometry ---- */

typedef struct {
    double height;        /* m, blade height                           */
    double radius;        /* m, surface-to-centre path (deepest depth) */
    double blade_width;   /* m, one-sided blade width                  */
    double blades_per_m2; /* blades per m^2 of ground footprint        */
} Clump;

/* vertical blades of length ~ height: one-sided leaf area per m^2 of ground
   is rho * w * h, spread through a volume h per m^2, hence
   rho_L = rho * w  (m^2 leaf / m^3). */
static double leaf_area_density(const Clump* c) {
    return c->blades_per_m2 * c->blade_width;
}

static int valid_clump(const Clump* c) {
    if (!c) return -1;
    if (c->height <= 0.0 || c->radius <= 0.0 ||
        c->blade_width <= 0.0 || c->blades_per_m2 < 0.0) return -2;
    return 0;
}

static int valid_lambda(double lambda) {
    return (lambda >= 380.0 && lambda <= 780.0) ? 0 : -1;
}

/* occlusion length lambda_o = 1/(G rho_L), in m */
static int occlusion_length(const Clump* c, double* out) {
    if (!out) return -1;
    int rc = valid_clump(c);
    if (rc) return rc;
    double rho_L = leaf_area_density(c);
    if (rho_L <= 0.0) return -3;
    *out = 1.0 / (G_LEAF * rho_L);
    return 0;
}

/* transmission length lambda_t(lambda) = lambda_o/(1 - tau(lambda)), in m */
static int transmission_length(const Clump* c, double lambda, double* out) {
    if (!out) return -1;
    if (valid_lambda(lambda)) return -4;
    double lo = 0.0;
    int rc = occlusion_length(c, &lo);
    if (rc) return rc;
    double tau = leaf_tau(lambda);
    double s = 1.0 - tau;
    if (s < 1.0e-3) s = 1.0e-3;     /* a perfectly clear blade never dims */
    *out = lo / s;
    return 0;
}

/* direct (unintercepted) beam at depth z, wavelength independent */
static int direct_flux(const Clump* c, double z, double* out) {
    if (!out) return -1;
    if (z < 0.0) return -5;
    double lo = 0.0;
    int rc = occlusion_length(c, &lo);
    if (rc) return rc;
    *out = exp(-z / lo);
    return 0;
}

/* forward flux at depth z: the solution of dF/dz = -k(1-tau)F with F(0)=1.
   Equal to exp(-z/lambda_t). */
static int forward_flux(const Clump* c, double z, double lambda, double* out) {
    if (!out) return -1;
    if (z < 0.0) return -5;
    if (valid_lambda(lambda)) return -4;
    double lo = 0.0;
    int rc = occlusion_length(c, &lo);
    if (rc) return rc;
    double tau = leaf_tau(lambda);
    /* solution of dF/dz = -k(1-tau)F, F(0)=1: the intercepted flux is
       removed at the reduced rate k(1-tau), so this dies away slower than
       the direct beam exp(-kz) by the factor 1/(1-tau). */
    double k = 1.0 / lo;
    double s = 1.0 - tau;
    if (s < 1.0e-3) s = 1.0e-3;
    *out = exp(-k * s * z);
    return 0;
}

/* light that has crossed at least one leaf = forward flux minus the direct
   beam; this is the term that carries the green tint. */
static int transmitted_flux(const Clump* c, double z, double lambda, double* out) {
    if (!out) return -1;
    double d = 0.0, f = 0.0;
    int rc = direct_flux(c, z, &d);
    if (rc) return rc;
    rc = forward_flux(c, z, lambda, &f);
    if (rc) return rc;
    *out = f - d;
    if (*out < 0.0) *out = 0.0;
    return 0;
}

/* transmitted / direct ratio; grows like exp(z*tau/lambda_o) - 1 */
static int transmission_ratio(const Clump* c, double z, double lambda, double* out) {
    if (!out) return -1;
    double d = 0.0, t = 0.0;
    int rc = direct_flux(c, z, &d);
    if (rc) return rc;
    rc = transmitted_flux(c, z, lambda, &t);
    if (rc) return rc;
    *out = d > 1.0e-12 ? t / d : 0.0;
    return 0;
}

/* density gate m = 1 - exp(-G rho_L R): 0 for a sparse clump, 1 for a dense
   one.  This is the probability a path to the centre hits a leaf. */
static int density_mask(const Clump* c, double* out) {
    if (!out) return -1;
    int rc = valid_clump(c);
    if (rc) return rc;
    double rho_L = leaf_area_density(c);
    *out = 1.0 - exp(-G_LEAF * rho_L * c->radius);
    return 0;
}

/* density (blades/m^2) at which the centre is half-shaded:
   G rho_L R = ln 2  ->  rho = ln2 / (G w R) */
static int density_threshold(const Clump* c, double* out) {
    if (!out) return -1;
    int rc = valid_clump(c);
    if (rc) return rc;
    *out = log(2.0) / (G_LEAF * c->blade_width * c->radius);
    return 0;
}

/* final interior shading factor at depth z: the depth profile switched on by
   the density gate.  1 = untouched exterior colour. */
static int interior_shade(const Clump* c, double z, double lambda, double* out) {
    if (!out) return -1;
    double m = 0.0, f = 0.0;
    int rc = density_mask(c, &m);
    if (rc) return rc;
    rc = forward_flux(c, z, lambda, &f);
    if (rc) return rc;
    *out = 1.0 - m * (1.0 - f);
    return 0;
}

/* normalised colour at depth z for the three visible bands (440/550/660).
   Returns the per-band shading factors before normalisation. */
static int deep_colour(const Clump* c, double z, double rgb[3]) {
    if (!rgb) return -1;
    static const double lam[3] = { 660.0, 550.0, 440.0 };  /* R,G,B */
    for (int i = 0; i < 3; i++) {
        int rc = interior_shade(c, z, lam[i], &rgb[i]);
        if (rc) return rc;
    }
    return 0;
}

/* green excess of a colour: (G - (R+B)/2) / (G + (R+B)/2), 0 = neutral */
static double green_excess(double r, double g, double b) {
    double other = 0.5 * (r + b);
    double s = g + other;
    return s > 1.0e-12 ? (g - other) / s : 0.0;
}

/* ---- self test ---- */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

/* independent numerical check: integrate dF/dz = -k(1-tau)F layer by layer,
   and the direct beam exp(-kz), at the same slab size. */
static double layered_flux(const Clump* c, double z, double lambda, int n) {
    double lo = 0.0;
    occlusion_length(c, &lo);
    double k = 1.0 / lo;
    double tau = leaf_tau(lambda);
    double dz = z / (double)n;
    double f = 1.0;
    for (int i = 0; i < n; i++) f *= (1.0 - k * (1.0 - tau) * dz);
    return f;
}

/* fit an e-folding length from the numerical flux at two deep points */
static double fit_length(const Clump* c, double lambda, double z0, double z1, int n) {
    double f0 = layered_flux(c, z0, lambda, n);
    double f1 = layered_flux(c, z1, lambda, n);
    if (f0 <= 0.0 || f1 <= 0.0 || f1 >= f0) return -1.0;
    return (z1 - z0) / log(f0 / f1);
}

int main(void) {
    /* reference dense clump: 6000 blades/m^2, 7 mm wide, 0.35 m tall,
       0.12 m from the surface to the centre */
    Clump dense = { 0.35, 0.12, 0.007, 6000.0 };
    Clump sparse = { 0.35, 0.12, 0.007, 400.0 };
    double lo = 0.0, lt_g = 0.0, lt_r = 0.0, lt_b = 0.0;

    /* --- attenuation lengths ---------------------------------------- */
    check("occl_ok", occlusion_length(&dense, &lo) == 0);
    check("occl_len_value", lo > 0.02 && lo < 0.08);
    check("trans_g_ok", transmission_length(&dense, 550.0, &lt_g) == 0);
    check("trans_r_ok", transmission_length(&dense, 660.0, &lt_r) == 0);
    check("trans_b_ok", transmission_length(&dense, 440.0, &lt_b) == 0);
    check("trans_slower_than_occl", lt_g > 1.8 * lo && lt_r > lo);
    check("green_slower_than_red", lt_g > 1.6 * lt_r);
    check("trans_formula", fabs(lt_g - lo / (1.0 - leaf_tau(550.0))) < 1e-12);

    /* the analytic transmission length matches the fitted e-folding length
       of the layer-by-layer integration to well inside the 20% budget */
    {
        double fit_g = fit_length(&dense, 550.0, 6.0 * lt_g, 8.0 * lt_g, 200000);
        check("length_measured_g", fit_g > 0.0 && fabs(fit_g - lt_g) / lt_g < 0.02);
        double fit_r = fit_length(&dense, 660.0, 6.0 * lt_r, 8.0 * lt_r, 200000);
        check("length_measured_r", fit_r > 0.0 && fabs(fit_r - lt_r) / lt_r < 0.02);
    }

    /* --- depth profiles --------------------------------------------- */
    {
        double d = 0.0, fg = 0.0, fr = 0.0;
        check("direct_surface", direct_flux(&dense, 0.0, &d) == 0 && fabs(d - 1.0) < 1e-12);
        check("forward_surface", forward_flux(&dense, 0.0, 550.0, &fg) == 0 &&
                                 fabs(fg - 1.0) < 1e-9);
        check("flux_attenuates", forward_flux(&dense, 2.0 * lo, 550.0, &fg) == 0 &&
                                 fg < 1.0 && fg > 0.0);
        /* independent integration agrees with the closed form */
        double num = layered_flux(&dense, 2.0 * lo, 550.0, 100000);
        check("flux_matches_layers", fabs(num - fg) / fg < 0.005);

        double zc = dense.radius;
        direct_flux(&dense, zc, &d);
        forward_flux(&dense, zc, 550.0, &fg);
        forward_flux(&dense, zc, 660.0, &fr);
        check("deep_direct_dark", d < 0.15);
        check("deep_forward_brighter_than_direct", fg > 2.5 * d);
        check("deep_green_brighter_than_red", fg > 2.5 * fr);
    }

    /* the transmission/direct ratio grows with depth */
    {
        double r1 = 0.0, r2 = 0.0;
        transmission_ratio(&dense, lo, 550.0, &r1);
        transmission_ratio(&dense, 3.0 * lo, 550.0, &r2);
        check("ratio_grows", r2 > r1 && r1 > 0.0);
    }

    /* --- density gate ----------------------------------------------- */
    {
        double md = 0.0, ms = 0.0, th = 0.0;
        check("mask_dense", density_mask(&dense, &md) == 0 && md > 0.85);
        check("mask_sparse", density_mask(&sparse, &ms) == 0 && ms < 0.20);
        check("mask_ordered", md > ms);
        check("threshold_ok", density_threshold(&dense, &th) == 0);
        /* the threshold density really half-shades the centre */
        Clump at_th = dense;
        at_th.blades_per_m2 = th;
        double m2 = 0.0;
        density_mask(&at_th, &m2);
        check("threshold_half_mask", fabs(m2 - 0.5) < 1e-6);
        check("threshold_between", th > sparse.blades_per_m2 && th < dense.blades_per_m2);

        /* sparse clump keeps its colour: no depth darkening */
        double s_s = 0.0, s_d = 0.0;
        interior_shade(&sparse, sparse.radius, 550.0, &s_s);
        interior_shade(&dense, dense.radius, 550.0, &s_d);
        check("sparse_barely_darkens", s_s > 0.8);
        check("dense_darkens", s_d < 0.75);
        check("density_gates", s_s > s_d);
    }

    /* --- deep colour and green shift -------------------------------- */
    {
        double rgb[3], rgb_sparse[3];
        check("colour_ok", deep_colour(&dense, dense.radius, rgb) == 0);
        deep_colour(&sparse, sparse.radius, rgb_sparse);
        double ex = green_excess(rgb[0], rgb[1], rgb[2]);
        double ex_s = green_excess(rgb_sparse[0], rgb_sparse[1], rgb_sparse[2]);
        double gr = rgb[1] / rgb[0];
        check("deep_is_green", ex > 0.30);
        check("deep_green_ratio", gr > 1.9);
        check("sparse_near_neutral", ex_s < 0.15);
        check("green_shift_needs_density", ex > ex_s + 0.2);

        /* the green shift deepens monotonically */
        double prev = -1.0;
        int mono = 1;
        for (int i = 0; i <= 10; i++) {
            double z = 0.02 + 0.01 * (double)i;
            deep_colour(&dense, z, rgb);
            double e = green_excess(rgb[0], rgb[1], rgb[2]);
            if (e < prev - 1e-6) mono = 0;
            prev = e;
        }
        check("green_shift_monotone", mono);
    }

    /* --- inputs ----------------------------------------------------- */
    check("bad_clump", occlusion_length(NULL, &lo) == -1);
    check("bad_geometry", occlusion_length(&(Clump){0.0, 0.12, 0.007, 6000.0}, &lo) == -2);
    check("bad_lambda", transmission_length(&dense, 900.0, &lt_g) == -4);
    check("bad_depth", direct_flux(&dense, -0.1, &lo) == -5);

    /* --- reported numbers ------------------------------------------- */
    double md = 0.0, th = 0.0, sR = 0.0, sG = 0.0, sB = 0.0;
    density_mask(&dense, &md);
    density_threshold(&dense, &th);
    interior_shade(&dense, dense.radius, 660.0, &sR);
    interior_shade(&dense, dense.radius, 550.0, &sG);
    interior_shade(&dense, dense.radius, 440.0, &sB);

    double d_c = 0.0, fg_c = 0.0, fr_c = 0.0, ratio_g = 0.0, ratio_r = 0.0;
    direct_flux(&dense, dense.radius, &d_c);
    forward_flux(&dense, dense.radius, 550.0, &fg_c);
    forward_flux(&dense, dense.radius, 660.0, &fr_c);
    transmission_ratio(&dense, dense.radius, 550.0, &ratio_g);
    transmission_ratio(&dense, dense.radius, 660.0, &ratio_r);

    printf("\n-- attenuation lengths (dense clump, rho_L=%.1f m2/m3) --\n",
           leaf_area_density(&dense));
    printf("occlusion  lambda_o      = %.4f m  (%.1f cm)\n", lo, lo * 100.0);
    printf("transmit   lambda_t(550) = %.4f m  (%.1f cm)  = %.2f x lambda_o\n",
           lt_g, lt_g * 100.0, lt_g / lo);
    printf("transmit   lambda_t(660) = %.4f m  (%.1f cm)  = %.2f x lambda_o\n",
           lt_r, lt_r * 100.0, lt_r / lo);
    printf("transmit   lambda_t(440) = %.4f m  (%.1f cm)  = %.2f x lambda_o\n",
           lt_b, lt_b * 100.0, lt_b / lo);
    printf("leaf forward tau: 550nm %.3f  660nm %.3f  440nm %.3f\n",
           leaf_tau(550.0), leaf_tau(660.0), leaf_tau(440.0));

    printf("\n-- centre of the clump (z = %.2f m) --\n", dense.radius);
    printf("direct D = %.4f   forward F(550) = %.4f   F(660) = %.4f\n",
           d_c, fg_c, fr_c);
    printf("transmitted/direct: green %.2f   red %.2f\n", ratio_g, ratio_r);
    printf("density mask m = %.3f\n", md);
    printf("shaded colour (R,G,B) = %.3f %.3f %.3f   G/R = %.2f\n",
           sR, sG, sB, sG / sR);
    printf("green excess = %.3f\n", green_excess(sR, sG, sB));

    printf("\n-- density threshold --\n");
    printf("half-shaded density rho_th = %.0f blades/m2  (rho_L=%.1f, LAI=%.2f)\n",
           th, th * dense.blade_width, th * dense.blade_width * dense.height);
    printf("reference dense %.0f/m2 -> m=%.3f; sparse %.0f/m2 -> m=%.3f\n",
           dense.blades_per_m2, md, sparse.blades_per_m2,
           1.0 - exp(-G_LEAF * leaf_area_density(&sparse) * sparse.radius));

    printf("\nall_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
