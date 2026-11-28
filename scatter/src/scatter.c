/* scatter: Poisson-disk grass placement on an arbitrary shape.

   Pure random placement clumps and voids: some patches land far above the mean
   density while others stay empty. A minimum spacing d removes both by
   construction: no two plants are closer than d, and every cell of the sampling
   lattice receives its own darts instead of the whole field competing in one
   draw.

   Calibration (measured, see README):
     d = 0.82 / sqrt(plants_per_m2)   the 0.82 is the square root of the fill
                                      factor 0.68 that a hard-core sampler
                                      actually occupies of each d^2 cell
     k = 32 (cell/d)^3 darts per lattice cell of side 1/sqrt(plants_per_m2)
     ring = 2 d of virtual points outside the shape boundary

   The virtual ring is sampled at the same density as the interior and is only
   used as a blocker: a boundary plant may be rejected by a virtual neighbour,
   which is what a plant one spacing inland already gets for free. Ring points
   are never emitted. Without it the first spacing-wide band along the edge
   comes out at 1.27x the interior density, because clipping drops rejected
   plants instead of pushing them inward; with it the band comes back to 1.01x.
*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* measured: a full run packs only this fraction (0.68) of the d^2 exclusion area */
#define SCATTER_SPACING_COEF 0.82
/* dart budget per cell at cell = spacing, scaled by (cell/spacing)^3 */
#define SCATTER_ATTEMPTS 32
/* virtual points extend this many spacings past the shape boundary */
#define SCATTER_RING 2.0

typedef double (*scatter_sdf_fn)(double x, double z, const void* ctx);

typedef struct { double x, z; } ScatterPoint;
typedef struct { double x0, z0, x1, z1; } ScatterBounds;

typedef struct {
    double per_m2;
    double spacing;   /* d */
    double cell;      /* lattice cell side, 1/sqrt(per_m2) */
    int attempts;     /* darts per cell */
    double ring;      /* width of the virtual band outside the shape */
} ScatterPlan;

typedef struct {
    long attempts;
    long emitted;
    long virtual_points;
} ScatterStats;

/* ---------- plan ---------- */

static double scatter_spacing(double per_m2) {
    if (!(per_m2 > 0.0)) return -1.0;
    return SCATTER_SPACING_COEF / sqrt(per_m2);
}

/* Darts per cell. Each dart lands in a cell of side L and finds room with
   probability roughly (d/L)^2, so a cell near the high-density end of the
   range needs of order (L/d)^3 darts before one is accepted. Fewer darts
   starve the cell and thin the field; past this budget the field stops
   filling and the extra darts only cost time. Measured: the fill curve
   knees at k ~ 24 for L/d = 2, ~60 for L/d = 2.5, ~370 for L/d = 4. */
static int scatter_attempts(double spacing, double cell) {
    if (!(spacing > 0.0) || !(cell > 0.0)) return -1;
    double ratio = cell / spacing;
    long k = lround(SCATTER_ATTEMPTS * ratio * ratio * ratio);
    if (k < 12) k = 12;
    if (k > 65536) k = 65536;
    return (int)k;
}

static int scatter_plan(double per_m2, ScatterPlan* p) {
    if (!p || !(per_m2 > 0.0)) return -1;
    p->per_m2 = per_m2;
    p->spacing = scatter_spacing(per_m2);
    p->cell = 1.0 / sqrt(per_m2);
    p->attempts = scatter_attempts(p->spacing, p->cell);
    p->ring = SCATTER_RING * p->spacing;
    return 0;
}

/* ---------- spatial hash ---------- */

typedef struct {
    double x, z;
    int real;
} Site;

typedef struct {
    Site* site;
    int n, cap;
    int* head;
    int* next;
    int gw, gh;
    long cells;
    double cell, ox, oz, r2;
} Grid;

static int grid_init(Grid* g, double r, double x0, double z0, double x1, double z1) {
    long gw = (long)floor((x1 - x0) / (r / sqrt(2.0))) + 3;
    long gh = (long)floor((z1 - z0) / (r / sqrt(2.0))) + 3;
    if (gw < 1 || gh < 1 || gw > 2000000000L || gh > 2000000000L) return -1;
    if (gw * gh > 256L * 1024 * 1024) return -2;  /* would need >1 GB of head[] */
    g->head = malloc(sizeof(int) * (size_t)(gw * gh));
    if (!g->head) return -3;
    g->site = NULL;
    g->n = 0;
    g->cap = 0;
    g->next = NULL;
    for (long i = 0; i < gw * gh; i++) g->head[i] = -1;
    g->gw = (int)gw;
    g->gh = (int)gh;
    g->cells = gw * gh;
    g->cell = r / sqrt(2.0);
    g->ox = x0;
    g->oz = z0;
    g->r2 = r * r;
    return 0;
}

static void grid_free(Grid* g) {
    free(g->site);
    free(g->next);
    free(g->head);
    g->site = NULL;
    g->next = NULL;
    g->head = NULL;
    g->n = g->cap = 0;
}

static int grid_push(Grid* g, double x, double z, int real) {
    int i = (int)floor((x - g->ox) / g->cell);
    int j = (int)floor((z - g->oz) / g->cell);
    if (i < 0 || j < 0 || i >= g->gw || j >= g->gh) return 0;
    if (g->n == g->cap) {
        int cap = g->cap ? g->cap * 2 : 4096;
        Site* site = realloc(g->site, sizeof(Site) * (size_t)cap);
        if (!site) return -1;
        g->site = site;
        int* next = realloc(g->next, sizeof(int) * (size_t)cap);
        if (!next) return -1;
        g->next = next;
        g->cap = cap;
    }
    int c = j * g->gw + i;
    g->site[g->n].x = x;
    g->site[g->n].z = z;
    g->site[g->n].real = real;
    g->next[g->n] = g->head[c];
    g->head[c] = g->n;
    g->n++;
    return 1;
}

/* 1 when no stored site lies within the minimum spacing of (x, z) */
static int grid_free_at(const Grid* g, double x, double z) {
    int i = (int)floor((x - g->ox) / g->cell);
    int j = (int)floor((z - g->oz) / g->cell);
    if (i < 0 || j < 0 || i >= g->gw || j >= g->gh) return 0;
    for (int jj = j - 2; jj <= j + 2; jj++) {
        if (jj < 0 || jj >= g->gh) continue;
        for (int ii = i - 2; ii <= i + 2; ii++) {
            if (ii < 0 || ii >= g->gw) continue;
            for (int p = g->head[jj * g->gw + ii]; p != -1; p = g->next[p]) {
                double dx = g->site[p].x - x;
                double dz = g->site[p].z - z;
                if (dx * dx + dz * dz < g->r2) return 0;
            }
        }
    }
    return 1;
}

/* ---------- sampling ---------- */

static uint64_t rng_state = 0x9E3779B97F4A7C15ull;

static uint64_t rng_next(void) {
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    return rng_state = x;
}

static double rng_unit(void) {
    return (double)(rng_next() >> 11) * (1.0 / 9007199254740992.0);
}

/* Fill `out` with points inside the shape (sdf > 0) at least plan->spacing
   apart, at most `cap` of them. Cells are visited in random order; each gets
   plan->attempts darts. A cell whose whole square lies outside the shape and
   its ring is skipped, so sampling is clipped to the shape rather than its
   bounding box. Returns the number emitted, or a negative error.

   sdf must be a distance (positive inside, negative outside). For the ring and
   the clip it only has to be conservative: equal to or smaller than the true
   distance outside the shape. */
static int scatter_run(scatter_sdf_fn sdf, const void* ctx, const ScatterBounds* b,
                       const ScatterPlan* p, uint64_t seed,
                       ScatterPoint* out, int cap, ScatterStats* stats) {
    ScatterStats local = { 0, 0, 0 };
    if (!stats) stats = &local;
    *stats = local;
    if (!sdf || !b || !p || !(p->spacing > 0.0) || !(p->cell > 0.0) ||
        p->attempts < 1 || p->ring < 0.0 || cap < 0 || (cap > 0 && !out))
        return -1;

    double d = p->spacing;
    double w = p->ring;
    double ex0 = b->x0 - w, ez0 = b->z0 - w;
    double ex1 = b->x1 + w, ez1 = b->z1 + w;
    if (!(ex1 > ex0) || !(ez1 > ez0)) return -1;

    long nx = (long)ceil((ex1 - ex0) / p->cell);
    long nz = (long)ceil((ez1 - ez0) / p->cell);
    if (nx < 1 || nz < 1 || nx * nz > 64L * 1024 * 1024) return -2;

    long cells = nx * nz;
    int* order = malloc(sizeof(int) * (size_t)cells);
    if (!order) return -3;
    for (long i = 0; i < cells; i++) order[i] = (int)i;

    Grid g;
    int gerr = grid_init(&g, d, ex0, ez0, ex1, ez1);
    if (gerr != 0) {
        free(order);
        return gerr == -2 ? -2 : -3;
    }

    rng_state = seed ? seed : 0x9E3779B97F4A7C15ull;
    for (long i = cells - 1; i > 0; i--) {
        long j = (long)(rng_unit() * (double)(i + 1));
        if (j > i) j = i;
        int t = order[i];
        order[i] = order[j];
        order[j] = t;
    }

    const double cell_radius = p->cell * 0.70710678118654752;
    int stored = 0;
    int done = 0;
    for (long oi = 0; oi < cells && !done; oi++) {
        int cx = order[oi] % (int)nx;
        int cz = order[oi] / (int)nx;
        double ccx = ex0 + (cx + 0.5) * p->cell;
        double ccz = ez0 + (cz + 0.5) * p->cell;
        /* clip: skip cells that lie wholly outside the shape and its ring */
        if (sdf(ccx, ccz, ctx) < -(w + cell_radius)) continue;
        for (int t = 0; t < p->attempts; t++) {
            double x = ex0 + (cx + rng_unit()) * p->cell;
            double z = ez0 + (cz + rng_unit()) * p->cell;
            double sd = sdf(x, z, ctx);
            if (sd < -w) continue;
            stats->attempts++;
            if (!grid_free_at(&g, x, z)) continue;
            int real = sd > 0.0;
            if (grid_push(&g, x, z, real) != 1) continue;
            if (!real) {
                stats->virtual_points++;
                continue;
            }
            if (stored >= cap) {
                done = 1;
                break;
            }
            out[stored++] = (ScatterPoint){ x, z };
            stats->emitted = stored;
        }
    }

    grid_free(&g);
    free(order);
    return stored;
}

/* ---------- measurement helpers used by the self test ---------- */

typedef struct { double cx, cz, r; } Disk;
typedef struct { double x0, z0, x1, z1; } Rect;
typedef struct { Rect a, b; } El;

static double disk_sdf(double x, double z, const void* ctx) {
    const Disk* d = ctx;
    return d->r - hypot(x - d->cx, z - d->cz);
}

/* positive inside; outside it is the inscribed distance, which under-estimates
   the true distance near a corner and so only widens the ring a little */
static double rect_sdf(const Rect* r, double x, double z) {
    return fmin(fmin(x - r->x0, r->x1 - x), fmin(z - r->z0, r->z1 - z));
}

/* union: the max of the parts is exact outside, where the ring lives */
static double el_sdf(double x, double z, const void* ctx) {
    const El* e = ctx;
    return fmax(rect_sdf(&e->a, x, z), rect_sdf(&e->b, x, z));
}

/* nearest emitted neighbour of a point, skipping itself */
static int build_test_grid(Grid* g, const ScatterPoint* pts, int n, double spacing,
                           const ScatterBounds* b) {
    int err = grid_init(g, spacing, b->x0, b->z0, b->x1, b->z1);
    if (err != 0) return err;
    for (int i = 0; i < n; i++) grid_push(g, pts[i].x, pts[i].z, 1);
    return 0;
}

/* distance from (x, z) to the nearest of the first n sites, in spacing units */
static double probe(const Grid* g, const ScatterPoint* pts, int skip,
                    double x, double z, double spacing) {
    int i = (int)floor((x - g->ox) / g->cell);
    int j = (int)floor((z - g->oz) / g->cell);
    if (i < 0 || j < 0 || i >= g->gw || j >= g->gh) return 1e30;   /* outside: no site */
    double best = 1e30;
    for (int jj = j - 3; jj <= j + 3; jj++) {
        if (jj < 0 || jj >= g->gh) continue;
        for (int ii = i - 3; ii <= i + 3; ii++) {
            if (ii < 0 || ii >= g->gw) continue;
            for (int p = g->head[jj * g->gw + ii]; p != -1; p = g->next[p]) {
                if (p == skip) continue;
                const ScatterPoint* s = &pts[p];
                double dx = s->x - x, dz = s->z - z;
                double dd = dx * dx + dz * dz;
                if (dd < best) best = dd;
            }
        }
    }
    return sqrt(best) / spacing;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

/* density in the first spacing-wide band along the boundary over the density
   deeper than 3 spacings; disk areas are exact, so no Monte Carlo noise */
static double edge_ratio(scatter_sdf_fn sdf, const void* ctx, double R,
                         const ScatterPlan* p, int ring_on, uint64_t seed,
                         int* out_n) {
    ScatterPlan q = *p;
    q.ring = ring_on ? p->ring : 0.0;
    static ScatterPoint pts[400000];
    ScatterStats st;
    ScatterBounds b = { -R, -R, R, R };
    int n = scatter_run(sdf, ctx, &b, &q, seed, pts, 400000, &st);
    int nb = 0, nc = 0;
    for (int i = 0; i < n; i++) {
        double dist = R - hypot(pts[i].x, pts[i].z);
        if (dist < p->spacing) nb++;
        else if (dist > 3.0 * p->spacing) nc++;
    }
    double ab = M_PI * (R * R - (R - p->spacing) * (R - p->spacing));
    double ac = M_PI * (R - 3.0 * p->spacing) * (R - 3.0 * p->spacing);
    if (out_n) *out_n = n;
    if (ab <= 0.0 || ac <= 0.0 || nc == 0) return -1.0;
    return ((double)nb / ab) / ((double)nc / ac);
}

int main(void) {
    const double R = 3.0;
    Disk disk = { 0.0, 0.0, R };
    ScatterBounds bounds = { -R, -R, R, R };
    ScatterPlan p;
    ScatterStats st;

    check("plan_ok", scatter_plan(400.0, &p) == 0);
    check("spacing_value", fabs(p.spacing - 0.041) < 1e-12);
    check("spacing_root_law",
          fabs(scatter_spacing(100.0) / scatter_spacing(400.0) - 2.0) < 1e-12);
    check("spacing_falls", scatter_spacing(1600.0) < scatter_spacing(400.0));
    check("cell_value", fabs(p.cell - 0.05) < 1e-12);
    check("attempts_value", p.attempts == 58);
    check("attempts_grows_for_small_spacing",
          scatter_attempts(0.5 * p.spacing, 2.0 * p.cell) > p.attempts);
    check("attempts_clamped_low", scatter_attempts(3.0 * p.cell, p.cell) == 12);
    check("ring_value", fabs(p.ring - 2.0 * p.spacing) < 1e-12);
    check("bad_plan", scatter_plan(0.0, &p) == -1);

    double area = M_PI * R * R;
    static ScatterPoint pts[400000];
    int n = scatter_run(disk_sdf, &disk, &bounds, &p, 12345, pts, 400000, &st);
    check("run_ok", n > 0);
    check("density_ok", fabs((double)n / area / 400.0 - 1.0) < 0.05);
    ScatterStats run_stats = st;

    Grid tg;
    check("test_grid_ok", build_test_grid(&tg, pts, n, p.spacing, &bounds) == 0);
    double min_nn = 1e30;
    for (int i = 0; i < n; i++) {
        double nn = probe(&tg, pts, i, pts[i].x, pts[i].z, p.spacing);
        if (nn < min_nn) min_nn = nn;
    }
    check("spacing_holds", min_nn >= 1.0 - 1e-6);

    /* hole size: probe a fine grid and take the worst distance to a plant */
    double cover = 0.0, cover_q = 0.0;
    {
        enum { H = 240 };
        double vals[H * H];
        int m = 0;
        for (int j = 0; j < H; j++) {
            for (int i = 0; i < H; i++) {
                double x = -R + (i + 0.5) * 2.0 * R / H;
                double z = -R + (j + 0.5) * 2.0 * R / H;
                if (x * x + z * z > R * R) continue;
                vals[m++] = probe(&tg, pts, -1, x, z, p.spacing);
            }
        }
        for (int i = 0; i < m; i++) {
            double v = vals[i];
            int j = i - 1;
            while (j >= 0 && vals[j] > v) { vals[j + 1] = vals[j]; j--; }
            vals[j + 1] = v;
        }
        cover = vals[m - 1];
        cover_q = vals[(int)(0.999 * (m - 1))];
    }

    grid_free(&tg);

    double er_on = 0.0, er_off = 0.0;
    int seeds = 5;
    for (int s = 0; s < seeds; s++) {
        er_on += edge_ratio(disk_sdf, &disk, R, &p, 1, 1000 + 17 * s, NULL) / seeds;
        er_off += edge_ratio(disk_sdf, &disk, R, &p, 0, 1000 + 17 * s, NULL) / seeds;
    }

    /* L-shaped field: clipping must keep the notch empty */
    El el = { { 0.0, 0.0, 4.0, 4.0 }, { 0.0, 4.0, 2.0, 6.0 } };
    ScatterBounds eb = { 0.0, 0.0, 4.0, 6.0 };
    ScatterPlan ep;
    scatter_plan(100.0, &ep);
    int en = scatter_run(el_sdf, &el, &eb, &ep, 777, pts, 400000, &st);
    int in_notch = 0, outside = 0;
    for (int i = 0; i < en; i++) {
        double sd = el_sdf(pts[i].x, pts[i].z, &el);
        if (sd <= 0.0) outside++;
        if (pts[i].x > 2.0 + 1e-9 && pts[i].z > 4.0 + 1e-9) in_notch++;
    }
    double el_area = 4.0 * 4.0 + 2.0 * 2.0;
    check("shape_run_ok", en > 0);
    check("shape_all_inside", outside == 0);
    check("shape_clipped", in_notch == 0);
    check("shape_density_ok", fabs((double)en / el_area / 100.0 - 1.0) < 0.08);

    check("edge_ratio_uniform", fabs(er_on - 1.0) < 0.05);
    check("edge_bias_without_ring", er_off > 1.15);

    check("bad_sdf", scatter_run(NULL, &disk, &bounds, &p, 1, pts, 10, &st) == -1);
    check("bad_cap", scatter_run(disk_sdf, &disk, &bounds, &p, 1, NULL, 5, &st) == -1);
    check("bad_bounds",
          scatter_run(disk_sdf, &disk, &(ScatterBounds){ 1, 1, -1, 1 }, &p, 1,
                      pts, 10, &st) == -1);

    printf("spacing=%.6f\n", p.spacing);
    printf("cell=%.6f\n", p.cell);
    printf("attempts=%.0f\n", (double)p.attempts);
    printf("ring=%.6f\n", p.ring);
    printf("emitted=%d\n", n);
    printf("density_ratio=%.4f\n", (double)n / area / 400.0);
    printf("min_nn_over_d=%.4f\n", min_nn);
    printf("cover_max_over_d=%.4f\n", cover);
    printf("cover_q999_over_d=%.4f\n", cover_q);
    printf("attempts_per_point=%.2f\n", (double)run_stats.attempts / run_stats.emitted);
    printf("virtual_per_emitted=%.3f\n", (double)run_stats.virtual_points / run_stats.emitted);
    printf("edge_core_ring=%.4f\n", er_on);
    printf("edge_core_noring=%.4f\n", er_off);
    printf("shape_density_ratio=%.4f\n", (double)en / el_area / 100.0);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
