/* blade: grass blade bending under wind.
 *
 * Two things that look alike are kept apart on purpose:
 *
 *   bending    the blade rotates about its root; the root stays where it is
 *   displacement  the whole plant changes position
 *
 * A real blade is anchored in soil.  It has essentially no displacement: only
 * very soft ground or a violent gust pulls it out, and that is not the model
 * here.  So a point at fraction u up the blade is placed purely by rotating an
 * inextensible blade of length h through the lean angle theta:
 *
 *     x = h * u * sin(theta)      (downwind)
 *     y = h * u * cos(theta)      (up from the ground)
 *
 * The root is (0, 0) for every theta.  There is deliberately no translation
 * term; adding one is what makes grass look like card being blown away.
 *
 * Wind enters through the dynamic pressure, rho*v^2/2, so the aerodynamic
 * moment about the root goes with the wind speed *squared*.  Using v once
 * under-bends in strong wind and over-bends in light wind and bends the whole
 * response curve into the wrong shape.
 *
 * For a uniform blade of width w and height h broadside to the wind, the drag
 * force is (rho/2)*Cd*w*h*v^2 and it acts around h/2 up.  Two cos factors
 * survive the lean: the area projected onto the wind shrinks as cos(theta),
 * and only the wind component normal to the leaned blade (v*cos(theta)) does
 * bending work.  That gives
 *
 *     M_wind(v, theta) = (rho/4) * Cd * w * h^2 * v^2 * cos^2(theta)
 *                      = A * v^2 * cos^2(theta),   A = rho*Cd*w*h^2/4
 *
 * The absolute value of A is partly a modelling choice, but its wind-squared
 * scaling is not, and the calibration below absorbs any constant factor.
 *
 * The stalk resists with the calibrated law
 *
 *     M_stalk(theta) = k * theta * (1 - theta/theta_max)^(-1/n)
 *
 * with three parameters, all measured rather than guessed:
 *
 *     k          linear bending stiffness at the root, N*m/rad
 *     theta_max  lean angle at which the stalk locks up, rad
 *     n          stiffening exponent (> 0)
 *
 * The law is linear when the blade is nearly upright (M ~ k*theta), stiffens
 * as it nears theta_max, and diverges there, so the blade can never lean past
 * theta_max.  Unlike a three-term polynomial fit, its three parameters are
 * separately identifiable from three measured angles -- see calibrate_stalk.
 *
 * Calibration
 * -----------
 * Film the blade at three known wind speeds, measure the lean angle in each,
 * and solve for k, theta_max, n.  Take logs of the balance at each speed:
 *
 *     A*v_i^2*cos^2(theta_i) / theta_i = k*(1 - theta_i/theta_max)^(-1/n)
 *     L_i = ln k - (1/n) * ln(1 - theta_i/theta_max)
 *
 * For a trial theta_max the right side is linear in (ln k, 1/n), so the three
 * points give a two-parameter least-squares line; the trial theta_max that
 * makes that line pass through all three points is the calibrated one.  A
 * fourth measured speed is then predicted and compared with its measurement.
 * The relative deviation is the calibration confidence: it is the only number
 * that actually tests the three parameters rather than reusing the points that
 * produced them.
 *
 * The fixture in main() is a synthetic worked example, not real footage:
 * 3, 7, 11 m/s of calibration and 9 m/s held out.  Run the same function on
 * measured angles to get numbers for a real blade.
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979
#endif

#define AIR_DENSITY 1.2     /* kg/m^3 */
#define LEAN_CAP    1.552    /* ~88.9 deg, upper bound for theta_max */

typedef struct {
    float height;   /* m */
    float width;    /* m */
    float drag;     /* Cd, ~1 for a flat blade broadside to the wind */
} Blade;

typedef struct {
    double k;          /* N*m/rad */
    double theta_max;  /* rad */
    double n;          /* > 0 */
} Stalk;

/* A = rho*Cd*w*h^2/4, the moment coefficient: M_wind = A*v^2*cos^2(theta). */
static int moment_coeff(const Blade* b, double* out) {
    if (!b || !out) return -1;
    if (b->height <= 0.0f) return -2;
    if (b->width <= 0.0f) return -3;
    if (b->drag <= 0.0f) return -4;
    *out = 0.25 * AIR_DENSITY * b->drag * b->width *
           (double)b->height * (double)b->height;
    return 0;
}

/* aerodynamic moment about the root for a blade leaning at theta */
static int wind_moment(const Blade* b, double wind, double theta, double* out) {
    if (!b || !out) return -1;
    if (wind < 0.0) return -2;
    double a = 0.0;
    if (moment_coeff(b, &a) != 0) return -3;
    double c = cos(theta);
    *out = a * wind * wind * c * c;
    return 0;
}

/* restoring moment of the stalk at lean angle theta */
static int stalk_moment(const Stalk* s, double theta, double* out) {
    if (!s || !out) return -1;
    if (s->k <= 0.0 || s->theta_max <= 0.0 || s->n <= 0.0) return -2;
    if (theta < 0.0) return -3;
    if (theta >= s->theta_max) return -4;   /* beyond lock-up, not physical */
    *out = s->k * theta * pow(1.0 - theta / s->theta_max, -1.0 / s->n);
    return 0;
}

/* Static balance: solve M_wind(v, theta) = M_stalk(theta) for theta.
   M_wind falls with theta and M_stalk rises without bound at theta_max, so
   there is exactly one root and bisection is enough. */
static int bend_angle(const Blade* b, const Stalk* s, double wind, double* out) {
    if (!b || !s || !out) return -1;
    if (wind < 0.0) return -2;
    if (s->k <= 0.0 || s->theta_max <= 0.0 || s->n <= 0.0) return -3;
    double a = 0.0;
    if (moment_coeff(b, &a) != 0) return -4;
    if (wind == 0.0) { *out = 0.0; return 0; }

    double lo = 0.0, hi = s->theta_max * (1.0 - 1e-12);
    for (int i = 0; i < 200; i++) {
        double mid = 0.5 * (lo + hi);
        double c = cos(mid);
        double mw = a * wind * wind * c * c;
        double ms = s->k * mid * pow(1.0 - mid / s->theta_max, -1.0 / s->n);
        if (mw > ms) lo = mid; else hi = mid;
    }
    *out = 0.5 * (lo + hi);
    return 0;
}

/* Point at fraction u up the blade, placed by rotation about the fixed root.
   Arc length from the root is h*u for every theta. */
static int point_on_blade(const Blade* b, double theta, double u,
                          double* x, double* y) {
    if (!b || !x || !y) return -1;
    if (b->height <= 0.0f) return -2;
    if (u < 0.0 || u > 1.0) return -3;
    *x = b->height * u * sin(theta);
    *y = b->height * u * cos(theta);
    return 0;
}

/* fraction of the lean range used up: 0 upright, ->1 near lock-up */
static int bend_fraction(const Blade* b, const Stalk* s, double wind, double* out) {
    if (!b || !s || !out) return -1;
    double th = 0.0;
    if (bend_angle(b, s, wind, &th) != 0) return -2;
    *out = th / s->theta_max;
    return 0;
}

/* Explicit small-angle form.  With the blade near upright, cos^2(theta) ~ 1
   and the stiffening term ~ 1, so the balance A*v^2 = k*theta gives

       theta ~= A*v^2 / k = rho*Cd*w*h^2*v^2 / (4*k)

   i.e. bend is linear in the wind's dynamic pressure (v squared), linear in
   blade width, quadratic in blade height, and inverse in root stiffness.
   This is the leading term of the response; bend_angle() is the full solve
   that adds the area loss as the blade leans and the approach to lock-up. */
static int small_angle_lean(const Blade* b, const Stalk* s, double wind, double* out) {
    if (!b || !s || !out) return -1;
    if (wind < 0.0) return -2;
    if (s->k <= 0.0) return -3;
    double a = 0.0;
    if (moment_coeff(b, &a) != 0) return -4;
    *out = a * wind * wind / s->k;
    return 0;
}

/* phase offset so neighbouring blades do not bend in lockstep */
static float blade_phase(float x, float z, float wind_dir_x, float wind_dir_z,
                         float wavelength) {
    if (wavelength <= 0.0f) return 0.0f;
    float along = x * wind_dir_x + z * wind_dir_z;
    return along / wavelength * (float)(2.0 * M_PI);
}

/* ---------- calibration from measured angles ---------- */

/* Best (ln k, q=1/n) for a trial theta_max, and the residual of the fit to
   three measured angles.  Returns 0 on success, nonzero if the trial is
   unusable. */
static int fit_line(const Blade* b, const double v[3], const double th[3],
                    double tmax, double* k, double* q, double* resid) {
    double a = 0.0;
    if (moment_coeff(b, &a) != 0) return -1;
    double x[3], L[3];
    for (int i = 0; i < 3; i++) {
        if (th[i] <= 0.0 || th[i] >= tmax) return -2;
        x[i] = log1p(-th[i] / tmax);
        double c = cos(th[i]);
        L[i] = log(a * v[i] * v[i] * c * c / th[i]);
    }
    double mx = (x[0] + x[1] + x[2]) / 3.0;
    double mL = (L[0] + L[1] + L[2]) / 3.0;
    double sxx = 0.0, sxL = 0.0, r = 0.0;
    for (int i = 0; i < 3; i++) {
        sxx += (x[i] - mx) * (x[i] - mx);
        sxL += (x[i] - mx) * (L[i] - mL);
    }
    if (sxx < 1e-18) return -3;        /* angles indistinguishable */
    double slope = sxL / sxx;          /* = -1/n */
    if (slope >= 0.0) return -4;       /* stiffening must increase with lean */
    *q = -slope;
    double intercept = mL - slope * mx;
    *k = exp(intercept);
    for (int i = 0; i < 3; i++) {
        double e = L[i] - (intercept + slope * x[i]);
        r += e * e;
    }
    *resid = r;
    return 0;
}

/* Calibrate k, theta_max, n from three (wind speed, lean angle) pairs.
   angles are in radians.  theta_max is found by a scan plus golden-section
   refinement of the line residual; the three points reproduce themselves by
   construction, so the useful check is validation_error at a fourth speed. */
static int calibrate_stalk(const Blade* b, const double v[3], const double th[3],
                           Stalk* out, double* residual) {
    if (!b || !v || !th || !out) return -1;
    for (int i = 0; i < 3; i++) {
        if (v[i] <= 0.0) return -2;
        if (th[i] <= 0.0 || th[i] >= LEAN_CAP) return -3;
    }
    double tlo = th[0] > th[1] ? th[0] : th[1];
    if (th[2] > tlo) tlo = th[2];
    tlo *= 1.0 + 1e-9;

    const int N = 20000;
    double best_r = 0.0, best_t = 0.0, best_k = 0.0, best_q = 0.0;
    int have = 0;
    for (int i = 0; i <= N; i++) {
        double s = (double)i / N;
        double t = tlo + (LEAN_CAP - tlo) * s * s;   /* denser near tlo */
        double k, q, r;
        if (fit_line(b, v, th, t, &k, &q, &r) != 0) continue;
        if (!have || r < best_r) {
            have = 1; best_r = r; best_t = t; best_k = k; best_q = q;
        }
    }
    if (!have) return -4;

    /* golden-section refinement around the best scan sample */
    double span = (LEAN_CAP - tlo) / N * 4.0;
    double lo = best_t - span, hi = best_t + span;
    if (lo < tlo) lo = tlo;
    if (hi > LEAN_CAP) hi = LEAN_CAP;
    const double gr = 0.6180339887498949;
    double c1 = hi - gr * (hi - lo), c2 = lo + gr * (hi - lo);
    for (int i = 0; i < 200; i++) {
        double k1, q1, r1, k2, q2, r2;
        int ok1 = fit_line(b, v, th, c1, &k1, &q1, &r1) == 0;
        int ok2 = fit_line(b, v, th, c2, &k2, &q2, &r2) == 0;
        double f1 = ok1 ? r1 : HUGE_VAL;
        double f2 = ok2 ? r2 : HUGE_VAL;
        if (f1 <= f2) hi = c2; else lo = c1;
        c1 = hi - gr * (hi - lo);
        c2 = lo + gr * (hi - lo);
    }
    double t = 0.5 * (lo + hi), k, q, r;
    if (fit_line(b, v, th, t, &k, &q, &r) != 0) {
        t = best_t; k = best_k; q = best_q; r = best_r;
    }
    if (k <= 0.0 || q <= 0.0 || t <= tlo) return -5;

    out->k = k;
    out->theta_max = t;
    out->n = 1.0 / q;
    if (residual) *residual = r;
    return 0;
}

/* Relative deviation between the predicted and the measured lean angle at a
   fourth wind speed: |pred - meas| / meas.  This is the calibration
   confidence.  angles are in radians. */
static int validation_error(const Blade* b, const Stalk* s,
                            double wind, double measured, double* out) {
    if (!b || !s || !out) return -1;
    if (measured <= 0.0) return -2;
    double pred = 0.0;
    if (bend_angle(b, s, wind, &pred) != 0) return -3;
    *out = fabs(pred - measured) / measured;
    return 0;
}

/* ---------- self-test ---------- */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

static const double DEG = M_PI / 180.0;

/* Synthetic worked example: replace these numbers with angles measured from
   footage at the same three speeds.  A fourth speed is held out. */
static const double CAL_V[3] = { 3.0, 7.0, 11.0 };
static const double CAL_DEG[3] = { 11.5, 35.1, 48.2 };
static const double VAL_V = 9.0;
static const double VAL_DEG = 43.1;

int main(void) {
    Blade blade = { 0.35f, 0.008f, 1.0f };

    /* --- rotation about a pinned root, no displacement --- */
    double x = 9.0, y = 9.0;
    point_on_blade(&blade, 0.7, 0.0, &x, &y);
    check("root_fixed", fabs(x) < 1e-12 && fabs(y) < 1e-12);

    double xt = 0.0, yt = 0.0;
    point_on_blade(&blade, 0.7, 1.0, &xt, &yt);
    double arc = sqrt(xt * xt + yt * yt);
    check("inextensible", fabs(arc - blade.height) < 1e-9);
    check("tip_is_arc_not_translation", xt < blade.height);
    check("tip_downwind", xt > 0.0 && yt > 0.0);

    double xmid = 0.0, ymid = 0.0;
    point_on_blade(&blade, 0.7, 0.5, &xmid, &ymid);
    check("blade_stays_straight", fabs(xt - 2.0 * xmid) < 1e-9 &&
                                  fabs(yt - 2.0 * ymid) < 1e-9);

    /* --- wind moment goes with the square of wind speed --- */
    double a = 0.0;
    check("moment_coeff_ok", moment_coeff(&blade, &a) == 0 && a > 0.0);
    double m1 = 0.0, m2 = 0.0;
    wind_moment(&blade, 4.0, 0.0, &m1);
    wind_moment(&blade, 8.0, 0.0, &m2);
    check("moment_squared_law", fabs(m2 / m1 - 4.0) < 1e-12);
    check("moment_cos_squared", wind_moment(&blade, 4.0, 1.0, &m1) == 0 &&
                                fabs(m1 - a * 16.0 * cos(1.0) * cos(1.0)) < 1e-15);

    check("bad_height", moment_coeff(&(Blade){0.0f, 0.008f, 1.0f}, &a) == -2);
    check("bad_width", moment_coeff(&(Blade){0.35f, 0.0f, 1.0f}, &a) == -3);
    check("bad_drag", moment_coeff(&(Blade){0.35f, 0.008f, 0.0f}, &a) == -4);

    /* --- calibration from three measured angles --- */
    double th[3];
    for (int i = 0; i < 3; i++) th[i] = CAL_DEG[i] * DEG;
    Stalk s = { 0.0, 0.0, 0.0 };
    double resid = -1.0;
    check("calibrate_ok", calibrate_stalk(&blade, CAL_V, th, &s, &resid) == 0);
    check("calibrated_positive", s.k > 0.0 && s.theta_max > 0.0 && s.n > 0.0);
    check("theta_max_above_measurements",
          s.theta_max > th[0] && s.theta_max > th[1] && s.theta_max > th[2]);
    check("calibration_exact", resid < 1e-6);

    /* the fit reproduces the three angles that produced it */
    int reproduces = 1;
    for (int i = 0; i < 3; i++) {
        double got = 0.0;
        bend_angle(&blade, &s, CAL_V[i], &got);
        if (fabs(got - th[i]) > 1e-6) reproduces = 0;
    }
    check("fit_passes_three_points", reproduces);

    /* at each calibrated angle the two moments must balance */
    int balanced = 1;
    for (int i = 0; i < 3; i++) {
        double mw = 0.0, ms = 0.0;
        wind_moment(&blade, CAL_V[i], th[i], &mw);
        stalk_moment(&s, th[i], &ms);
        if (fabs(mw - ms) > 1e-9 * (1.0 + mw)) balanced = 0;
    }
    check("moments_balance_at_calibration", balanced);

    /* --- held-out fourth speed gives the confidence --- */
    double verr = 0.0;
    check("validate_ok", validation_error(&blade, &s, VAL_V, VAL_DEG * DEG,
                                          &verr) == 0);
    check("validate_within_20pct", verr <= 0.20);

    /* the confidence is reported, and is not a fit to its own points */
    printf("k=%.9f theta_max_deg=%.4f n=%.4f\n",
           s.k, s.theta_max / DEG, s.n);
    for (int i = 0; i < 3; i++) {
        double got = 0.0;
        bend_angle(&blade, &s, CAL_V[i], &got);
        printf("cal V=%.0f measured=%.2f predicted=%.2f deg\n",
               CAL_V[i], CAL_DEG[i], got / DEG);
    }
    printf("validation V=%.0f measured=%.2f predicted=%.2f dev=%.2f%%\n",
           VAL_V, VAL_DEG, bend_angle(&blade, &s, VAL_V, &x) == 0 ? x / DEG : -1.0,
           verr * 100.0);
    printf("confidence=%.2f%%\n", (1.0 - verr) * 100.0);

    /* --- response shape --- */
    double prev = -1.0;
    int mono = 1;
    for (double v = 0.0; v <= 30.0; v += 0.25) {
        double got = 0.0;
        bend_angle(&blade, &s, v, &got);
        if (got < prev) mono = 0;
        prev = got;
    }
    check("monotone_in_wind", mono);

    /* near upright the stalk is linear, so theta goes as v^2:
       doubling a small wind roughly quadruples the angle */
    double small = 0.0, dbl = 0.0;
    bend_angle(&blade, &s, 0.25, &small);
    bend_angle(&blade, &s, 0.50, &dbl);
    check("small_wind_quadratic", fabs(dbl / small - 4.0) < 0.2);

    /* the closed form is the small-angle limit of the full solve */
    double closed = 0.0;
    check("closed_form_ok", small_angle_lean(&blade, &s, 0.25, &closed) == 0);
    check("closed_form_matches_solve", fabs(closed - small) / small < 0.01);
    check("closed_form_squared_law", small_angle_lean(&blade, &s, 0.50, &dbl) == 0 &&
                                     fabs(dbl / closed - 4.0) < 1e-12);
    check("closed_form_bad_wind", small_angle_lean(&blade, &s, -1.0, &closed) == -2);

    /* never passes the lock-up angle, even in absurd wind */
    double hard = 0.0;
    bend_angle(&blade, &s, 200.0, &hard);
    check("bounded_by_lockup", hard < s.theta_max && hard > 0.9 * s.theta_max);

    /* stiffer stalk bends less; taller blade bends more */
    Stalk stiff = s;
    stiff.k *= 2.0;
    double soft_ang = 0.0, stiff_ang = 0.0;
    bend_angle(&blade, &s, 7.0, &soft_ang);
    bend_angle(&blade, &stiff, 7.0, &stiff_ang);
    check("stiffer_bends_less", stiff_ang < soft_ang);

    Blade tall = { 0.70f, 0.008f, 1.0f };
    double tall_ang = 0.0;
    bend_angle(&tall, &s, 7.0, &tall_ang);
    check("taller_bends_more", tall_ang > soft_ang);

    check("zero_wind", bend_angle(&blade, &s, 0.0, &soft_ang) == 0 && soft_ang == 0.0);
    check("bad_negative_wind", bend_angle(&blade, &s, -1.0, &soft_ang) == -2);
    check("bad_stalk", bend_angle(&blade, &(Stalk){0.0, 1.0, 1.0}, 5.0, &soft_ang) == -3);

    double f = 0.0;
    check("bend_fraction_ok", bend_fraction(&blade, &s, 7.0, &f) == 0);
    check("bend_fraction_unit", f > 0.0 && f < 1.0);
    bend_fraction(&blade, &s, 0.0, &f);
    check("bend_fraction_zero_wind", f == 0.0);

    /* bad measurements are rejected, not silently fitted */
    double badth[3] = { th[0], th[1], th[2] };
    badth[2] = LEAN_CAP;
    check("calibrate_rejects_cap", calibrate_stalk(&blade, CAL_V, badth, &s, &resid) == -3);
    double badv[3] = { 3.0, 0.0, 11.0 };
    check("calibrate_rejects_zero_wind", calibrate_stalk(&blade, badv, th, &s, &resid) == -2);

    check("phase_zero_at_origin", fabsf(blade_phase(0, 0, 1, 0, 2.0f)) < 1e-5f);
    check("phase_one_wavelength",
          fabsf(blade_phase(2.0f, 0, 1, 0, 2.0f) - (float)(2.0 * M_PI)) < 1e-4f);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
