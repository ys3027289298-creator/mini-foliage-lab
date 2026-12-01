/* lod: distance-LOD transition with flicker-free progressive thinning.
 *
 * The old distance bands hard-switch a 10000-blade near level to a 5000-blade
 * far level at one threshold: a one-frame jump of 5000 instances.  This
 * module models the smooth replacement:
 *
 *   - a transition band of width W = dN / q * (v / fps), where dN is the
 *     two-level count difference and q the accepted per-frame count change;
 *   - inside the band each instance carries a FIXED deterministic key
 *     hash(seed, id), so its cull distance is fixed: every instance disappears
 *     at most once, no per-frame re-roll flicker, and the same seed reproduces
 *     the exact kept set;
 *   - two cullers are compared:
 *       fixed  : one global key threshold, O(N) per frame, no block state;
 *       strat  : spatial grid of B=m*m blocks, every block culls the same
 *                proportion via a stable per-block key rank (stratified
 *                sampling); unevenness is the across-block variance of kept
 *                counts V(B), and B is inverted from an upper bound U;
 *   - a dynamic-generation churn experiment shows when the stratified block
 *     state stops being valid (the stated counter-example).
 *
 * `make test` runs the self-checks (all `name=0/1` lines plus `all_ok`).
 * `./lod --fingerprint` prints the canonical kept-set fingerprints so two
 * process runs with the same seed can be diffed.
 */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

/* ------------------------------------------------------------------ */
/* original scaffold helpers (density / keep), kept and self-tested     */
/* ------------------------------------------------------------------ */

/* foliage lod: instance count from screen density */
static double density(double spacing, double dist, double focal) {
    if (spacing <= 0.0 || dist <= 0.0 || focal <= 0.0) return -1.0;
    double px = spacing * focal / dist;
    return px > 0.0 ? 1.0 / (px * px) : 1e9;
}

static int keep(int total, double ratio) {
    if (total <= 0 || ratio < 0.0) return -1;
    int k = (int)(total * ratio);
    return k < 1 ? 1 : k;
}

/* ------------------------------------------------------------------ */
/* design parameters (the lab scenario from the task)                   */
/* ------------------------------------------------------------------ */

enum { N_HI = 10000, N_LO = 5000 };     /* two LOD levels on the plot */
#define P_LO        0.5                 /* N_LO / N_HI */
#define CMAX        0.5                 /* max cull fraction across band */
#define FIELD_L     100.0               /* square plot side, m (1 ha) */
#define D0          100.0              /* old hard threshold centre, m */

#define V_CAM       6.0                 /* camera speed, m/s */
#define FPS         60.0                /* frames per second */
#define RATE_Q      50.0                /* accepted per-frame count change,
                                           blades/frame (= 0.5% of N_HI) */
#define W_DESIGN    10.0               /* required band width, m (result) */
#define T_FRAMES    100                 /* W / (v/fps) = 10 / 0.1 */

#define U_BOUND     25.0                /* unevenness upper bound, blades^2
                                           (RMS block-count scatter <= 5) */
#define M_CMP       11
#define B_CMP       (M_CMP * M_CMP)     /* common comparison grid: 11x11=121 */
#define M_DESIGN    10
#define B_DESIGN    (M_DESIGN * M_DESIGN) /* stratified design grid 10x10=100 */

#define R_SEEDS     48                  /* Monte-Carlo seeds for variance stats */
#define SEED0       20261202ULL         /* canonical reproducible seed */
#define CHURN_SEED  0x5EED1234ULL

#define N_REP_TIME  16                  /* timing repetitions (median) */
#define H_CHURN     60                  /* dynamic experiment frames */
#define CHI_CHURN   0.02                /* fraction of instances replaced/frame */

/* ------------------------------------------------------------------ */
/* deterministic hashing: fixed per-instance random numbers            */
/* ------------------------------------------------------------------ */

static uint64_t splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

#define INV_2P53 (1.0 / 9007199254740992.0)   /* 2^-53 */

/* uniform key in [0,1) for instance `id` under `seed`; stable for life */
static double key01(uint64_t seed, int id) {
    uint64_t inner = splitmix64((uint64_t)id + 1ULL);
    uint64_t h = splitmix64(seed ^ inner);
    return (double)(h >> 11) * INV_2P53;
}

/* deterministic uniform position in [0, L) on axis 0=x, 1=y */
static double pos01(uint64_t seed, int id, int axis) {
    uint64_t x = seed
               + (uint64_t)axis * 0x9E3779B97F4A7C15ULL
               + (uint64_t)id * 0x85EBCA77C2B2AE63ULL;
    uint64_t h = splitmix64(x);
    return (double)(h >> 11) * INV_2P53;
}

typedef struct {
    double u;      /* fixed key */
    double x, y;   /* world position, m */
    int bid;       /* spatial block id for the current grid */
} Inst;

static void build_scenario(uint64_t seed, Inst* ins) {
    for (int i = 0; i < N_HI; i++) {
        ins[i].u = key01(seed, i);
        ins[i].x = pos01(seed, i, 0) * FIELD_L;
        ins[i].y = pos01(seed, i, 1) * FIELD_L;
        ins[i].bid = 0;
    }
}

static void assign_blocks(Inst* ins, int n, int m) {
    for (int i = 0; i < n; i++) {
        int bx = (int)(ins[i].x / FIELD_L * (double)m);
        int by = (int)(ins[i].y / FIELD_L * (double)m);
        if (bx < 0) bx = 0;
        if (bx >= m) bx = m - 1;
        if (by < 0) by = 0;
        if (by >= m) by = m - 1;
        ins[i].bid = bx + by * m;
    }
}

/* ------------------------------------------------------------------ */
/* unevenness metric: across-block variance of kept counts             */
/* ------------------------------------------------------------------ */

static double block_variance(const int* counts, int B, double* mean_out) {
    double mu = 0.0;
    for (int b = 0; b < B; b++) mu += counts[b];
    mu /= (double)B;
    double s = 0.0;
    for (int b = 0; b < B; b++) {
        double d = (double)counts[b] - mu;
        s += d * d;
    }
    if (mean_out) *mean_out = mu;
    return B > 1 ? s / (double)(B - 1) : 0.0;
}

/* analytic block-count variance.
 * Fixed global thinning, p = keep ratio, uniform i.i.d. scatter:
 *   K_b ~ Binomial(N, p/B)  ->  V_F(B) = N p/B (1 - p/B).
 * Stratified exact proportional quota K_b = floor/ceil(n_b/2):
 *   n_b ~ Binomial(N,1/B), Var(n_b) = N/B (1-1/B);
 *   rounding adds ~1/16 for the p=1/2 half-up quota ->
 *   V_S(B) = p^2 N/B (1 - 1/B) + 1/16. */
static double var_fixed_pred(int B, double p) {
    return (double)N_HI * p / (double)B * (1.0 - p / (double)B);
}
static double var_strat_pred(int B, double p) {
    return p * p * (double)N_HI / (double)B * (1.0 - 1.0 / (double)B)
         + 1.0 / 16.0;
}

/* smallest B whose analytic variance is <= U (search; README gives the
 * closed-form quadratic for the fixed case) */
static int min_blocks_for_bound(double U, int stratified) {
    for (int B = 2; B <= 20000; B++) {
        double v = stratified ? var_strat_pred(B, P_LO)
                              : var_fixed_pred(B, P_LO);
        if (v <= U) return B;
    }
    return -1;
}

/* ------------------------------------------------------------------ */
/* culler A: fixed global key threshold                                */
/* ------------------------------------------------------------------ */

/* cull fraction at frame k of the T_FRAMES-frame linear ramp:
 * c_k = CMAX * k / T_FRAMES = k / (2*T_FRAMES) */
static double cull_fraction_at(int k) {
    return (double)k / (2.0 * (double)T_FRAMES);
}

static void fixed_keep_flags(const Inst* ins, int n, int k, unsigned char* keep) {
    double c = cull_fraction_at(k);
    for (int i = 0; i < n; i++) keep[i] = (ins[i].u >= c) ? 1 : 0;
}

static int fixed_kept_total(const Inst* ins, int n, int k) {
    double c = cull_fraction_at(k);
    int tot = 0;
    for (int i = 0; i < n; i++) if (ins[i].u >= c) tot++;
    return tot;
}

static void fixed_block_counts(const Inst* ins, int n, int B, int k, int* kb) {
    memset(kb, 0, (size_t)B * sizeof(int));
    double c = cull_fraction_at(k);
    for (int i = 0; i < n; i++)
        if (ins[i].u >= c) kb[ins[i].bid]++;
}

/* ------------------------------------------------------------------ */
/* culler B: stratified per-block proportional quota + stable ranks    */
/* ------------------------------------------------------------------ */

typedef struct { double u; int id; } Item;
typedef struct { int start; int n; } Group;

static int cmp_item(const void* a, const void* b) {
    const Item* x = (const Item*)a;
    const Item* y = (const Item*)b;
    if (x->u < y->u) return -1;
    if (x->u > y->u) return 1;
    return (x->id > y->id) - (x->id < y->id);
}

/* group instances by block; each group's items are sorted by (u,id)
 * ascending, so the lowest-key `rem_b(k)` are the ones culled at frame k.
 * The quota is an exact integer monotone rule:
 *   rem_b(k) = floor(n_b*k/(2T) + 1/2) = (n_b*k + T) / (2T)   (T=100)
 * hence rem is non-decreasing in k: each instance is removed at most once. */
static Group* build_groups(const Inst* ins, int n, int m, Item* pool) {
    int B = m * m;
    int* cnt = (int*)calloc((size_t)B, sizeof(int));
    int* off = (int*)malloc((size_t)B * sizeof(int));
    int* pos = (int*)calloc((size_t)B, sizeof(int));
    Group* g = (Group*)malloc((size_t)B * sizeof(Group));
    if (!cnt || !off || !pos || !g) { free(cnt); free(off); free(pos); free(g); return NULL; }

    for (int i = 0; i < n; i++) cnt[ins[i].bid]++;
    int acc = 0;
    for (int b = 0; b < B; b++) { off[b] = acc; acc += cnt[b]; }
    for (int i = 0; i < n; i++) {
        int b = ins[i].bid;
        int slot = off[b] + pos[b]++;
        pool[slot].u = ins[i].u;
        pool[slot].id = i;
    }
    for (int b = 0; b < B; b++) {
        g[b].start = off[b];
        g[b].n = cnt[b];
        if (cnt[b] > 1)
            qsort(pool + off[b], (size_t)cnt[b], sizeof(Item), cmp_item);
    }
    free(cnt); free(off); free(pos);
    return g;
}

static int strat_cull_rem(int n_b, int k) {
    return (n_b * k + T_FRAMES) / (2 * T_FRAMES);   /* integer half-up */
}

/* kept count per block at frame k */
static void strat_block_counts(const Group* g, int B, int k, int* kb) {
    for (int b = 0; b < B; b++) {
        int rem = strat_cull_rem(g[b].n, k);
        kb[b] = g[b].n - rem;
    }
}

/* write the global kept-id bitmap for frame k */
static void strat_keep_flags(const Group* g, const Item* pool, int B, int n,
                             int k, unsigned char* keep) {
    memset(keep, 0, (size_t)n);
    for (int b = 0; b < B; b++) {
        int rem = strat_cull_rem(g[b].n, k);
        for (int j = rem; j < g[b].n; j++)
            keep[pool[g[b].start + j].id] = 1;
    }
}

/* FNV-1a 64 over kept ids (ascending id order, uint32 LE bytes) */
static uint64_t fnv1a_kept(const unsigned char* keep, int n) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (int i = 0; i < n; i++) {
        if (!keep[i]) continue;
        uint32_t id = (uint32_t)i;
        unsigned char b[4] = { (unsigned char)(id & 0xffu),
                               (unsigned char)((id >> 8) & 0xffu),
                               (unsigned char)((id >> 16) & 0xffu),
                               (unsigned char)((id >> 24) & 0xffu) };
        for (int j = 0; j < 4; j++) { h ^= b[j]; h *= 0x100000001b3ULL; }
    }
    return h;
}

/* ------------------------------------------------------------------ */
/* timing helper                                                       */
/* ------------------------------------------------------------------ */

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

static int cmp_double(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return (x > y) - (x < y);
}

static double median_ns(double* samples, int rep) {
    qsort(samples, (size_t)rep, sizeof(double), cmp_double);
    return samples[rep / 2];
}

/* ------------------------------------------------------------------ */
/* self-test scaffolding                                               */
/* ------------------------------------------------------------------ */

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}
static int near_rel(double a, double b, double rel) {
    double scale = fabs(b) > 1e-12 ? fabs(b) : 1.0;
    return fabs(a - b) <= rel * scale;
}

/* canonical fingerprint mode: same seed twice -> identical stdout */
static int fingerprint_mode(void) {
    Inst* ins = (Inst*)malloc((size_t)N_HI * sizeof(Inst));
    unsigned char* keep = (unsigned char*)malloc((size_t)N_HI);
    Item* pool = (Item*)malloc((size_t)N_HI * sizeof(Item));
    if (!ins || !keep || !pool) { fprintf(stderr, "oom\n"); return 2; }

    build_scenario(SEED0, ins);
    assign_blocks(ins, N_HI, M_DESIGN);

    fixed_keep_flags(ins, N_HI, T_FRAMES, keep);
    int fc = 0; for (int i = 0; i < N_HI; i++) fc += keep[i];
    uint64_t ffp = fnv1a_kept(keep, N_HI);

    Group* g = build_groups(ins, N_HI, M_DESIGN, pool);
    strat_keep_flags(g, pool, B_DESIGN, N_HI, T_FRAMES, keep);
    int sc = 0; for (int i = 0; i < N_HI; i++) sc += keep[i];
    uint64_t sfp = fnv1a_kept(keep, N_HI);

    printf("FP seed=%llu fixed_count=%d fixed_fp=0x%016llx "
           "strat_count=%d strat_fp=0x%016llx\n",
           (unsigned long long)SEED0, fc, (unsigned long long)ffp,
           sc, (unsigned long long)sfp);

    free(g); free(pool); free(keep); free(ins);
    return 0;
}

/* ------------------------------------------------------------------ */
/* dynamic-generation churn counter-example                             */
/* ------------------------------------------------------------------ */

typedef struct { uint64_t state; } Rng;
static uint64_t rng_next(Rng* r) {
    uint64_t x = r->state;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    r->state = x;
    return x;
}
static double rng_uniform(Rng* r) {
    return (double)(rng_next(r) >> 11) * INV_2P53;
}

typedef struct {
    double f_vmean;        /* mean across-block variance, fixed policy */
    double s_vmean;        /* mean variance, stratified rebuild policy */
    double stale_vend;     /* final variance, stale block structure */
    double stale_vmean;
    double stale_ratiodev; /* mean |k_b/n_b - p| across blocks/frames */
    long   f_flips;        /* spurious kept->culled flips of survivors */
    long   s_evictions;    /* rank evictions of previously kept survivors */
    double f_ns;           /* total timed frame-update ns, fixed */
    double s_rebuild_ns;  /* total timed per-frame rebuild ns, strat */
} DynStats;

/* replace chi*N random slots with newborn instances (new ids/positions) */
static void churn_population(Inst* ins, int* ids, int* next_id, Rng* rng,
                             int m, int nch) {
    for (int c = 0; c < nch; c++) {
        int j = (int)(rng_next(rng) % (uint64_t)N_HI);
        ids[j] = (*next_id)++;
        ins[j].u = key01(SEED0, ids[j]);
        ins[j].x = rng_uniform(rng) * FIELD_L;
        ins[j].y = rng_uniform(rng) * FIELD_L;
        int bx = (int)(ins[j].x / FIELD_L * (double)m);
        int by = (int)(ins[j].y / FIELD_L * (double)m);
        if (bx >= m) bx = m - 1;
        if (by >= m) by = m - 1;
        ins[j].bid = bx + by * m;
    }
}

static void run_dynamic(DynStats* ds) {
    int m = M_DESIGN, B = B_DESIGN, H = H_CHURN;
    int nch = (int)(CHI_CHURN * (double)N_HI);
    Inst* ins = (Inst*)malloc((size_t)N_HI * sizeof(Inst));
    Item* pool = (Item*)malloc((size_t)N_HI * sizeof(Item));
    unsigned char* keep = (unsigned char*)malloc((size_t)N_HI);
    unsigned char* prevkeep = (unsigned char*)malloc((size_t)N_HI);
    int* ids = (int*)malloc((size_t)N_HI * sizeof(int));
    int* previd = (int*)malloc((size_t)N_HI * sizeof(int));
    int* kb = (int*)malloc((size_t)B * sizeof(int));
    if (!ins || !pool || !keep || !prevkeep || !ids || !previd || !kb) {
        fprintf(stderr, "oom dynamic\n"); exit(2);
    }

    /* ---- policy F: stateless global fixed key threshold ---- */
    build_scenario(SEED0, ins);
    assign_blocks(ins, N_HI, m);
    for (int i = 0; i < N_HI; i++) ids[i] = i;
    int next_id = N_HI;
    Rng rng = { CHURN_SEED };
    fixed_keep_flags(ins, N_HI, T_FRAMES, prevkeep);
    memcpy(previd, ids, (size_t)N_HI * sizeof(int));

    double vsum = 0.0;
    ds->f_flips = 0; ds->f_ns = 0.0;
    for (int fr = 0; fr < H; fr++) {
        churn_population(ins, ids, &next_id, &rng, m, nch);
        double t0 = now_ns();
        fixed_keep_flags(ins, N_HI, T_FRAMES, keep);
        ds->f_ns += now_ns() - t0;
        for (int i = 0; i < N_HI; i++)
            if (ids[i] == previd[i] && prevkeep[i] && !keep[i]) ds->f_flips++;
        memcpy(prevkeep, keep, (size_t)N_HI);
        memcpy(previd, ids, (size_t)N_HI * sizeof(int));
        fixed_block_counts(ins, N_HI, B, T_FRAMES, kb);
        vsum += block_variance(kb, B, NULL);
    }
    ds->f_vmean = vsum / (double)H;

    /* ---- policy S-rebuild: fresh grid + quota + key rank every frame ---- */
    build_scenario(SEED0, ins);
    assign_blocks(ins, N_HI, m);
    for (int i = 0; i < N_HI; i++) ids[i] = i;
    next_id = N_HI;
    rng.state = CHURN_SEED;                 /* same churn sequence */
    Group* g0 = build_groups(ins, N_HI, m, pool);
    strat_keep_flags(g0, pool, B, N_HI, T_FRAMES, prevkeep);
    free(g0);
    memcpy(previd, ids, (size_t)N_HI * sizeof(int));

    vsum = 0.0;
    ds->s_evictions = 0; ds->s_rebuild_ns = 0.0;
    for (int fr = 0; fr < H; fr++) {
        churn_population(ins, ids, &next_id, &rng, m, nch);
        double t0 = now_ns();
        Group* g = build_groups(ins, N_HI, m, pool);
        strat_keep_flags(g, pool, B, N_HI, T_FRAMES, keep);
        strat_block_counts(g, B, T_FRAMES, kb);
        ds->s_rebuild_ns += now_ns() - t0;
        for (int i = 0; i < N_HI; i++)
            if (ids[i] == previd[i] && prevkeep[i] && !keep[i]) ds->s_evictions++;
        memcpy(prevkeep, keep, (size_t)N_HI);
        memcpy(previd, ids, (size_t)N_HI * sizeof(int));
        vsum += block_variance(kb, B, NULL);
        free(g);
    }
    ds->s_vmean = vsum / (double)H;

    free(ids);
    free(kb); free(previd); free(prevkeep); free(keep); free(pool); free(ins);
}

/* The stale policy needs to mark newborn slots as admitted; implemented as a
   dedicated loop so the churn slot choices and the admission stay aligned. */
static void run_dynamic_stale(DynStats* ds) {
    int m = M_DESIGN, B = B_DESIGN, H = H_CHURN;
    int nch = (int)(CHI_CHURN * (double)N_HI);
    Inst* ins = (Inst*)malloc((size_t)N_HI * sizeof(Inst));
    Item* pool = (Item*)malloc((size_t)N_HI * sizeof(Item));
    unsigned char* stale = (unsigned char*)malloc((size_t)N_HI);
    int* ids = (int*)malloc((size_t)N_HI * sizeof(int));
    int* kb = (int*)malloc((size_t)B * sizeof(int));
    int* nb = (int*)malloc((size_t)B * sizeof(int));
    if (!ins || !pool || !stale || !ids || !kb || !nb) { fprintf(stderr, "oom\n"); exit(2); }

    build_scenario(SEED0, ins);
    assign_blocks(ins, N_HI, m);
    for (int i = 0; i < N_HI; i++) ids[i] = i;
    int next_id = N_HI;
    Rng rng = { CHURN_SEED };

    Group* g = build_groups(ins, N_HI, m, pool);
    strat_keep_flags(g, pool, B, N_HI, T_FRAMES, stale);
    free(g);

    double vsum = 0.0, rdev_sum = 0.0, vend = 0.0;
    for (int fr = 0; fr < H; fr++) {
        for (int c = 0; c < nch; c++) {
            int j = (int)(rng_next(&rng) % (uint64_t)N_HI);
            ids[j] = next_id++;
            ins[j].u = key01(SEED0, ids[j]);
            ins[j].x = rng_uniform(&rng) * FIELD_L;
            ins[j].y = rng_uniform(&rng) * FIELD_L;
            int bx = (int)(ins[j].x / FIELD_L * (double)m);
            int by = (int)(ins[j].y / FIELD_L * (double)m);
            if (bx >= m) bx = m - 1;
            if (by >= m) by = m - 1;
            ins[j].bid = bx + by * m;
            stale[j] = 1;   /* naive incremental maintenance: newborn kept */
        }
        memset(kb, 0, (size_t)B * sizeof(int));
        memset(nb, 0, (size_t)B * sizeof(int));
        for (int i = 0; i < N_HI; i++) { nb[ins[i].bid]++; if (stale[i]) kb[ins[i].bid]++; }
        double v = block_variance(kb, B, NULL);
        vsum += v; vend = v;
        for (int b = 0; b < B; b++)
            rdev_sum += fabs((double)kb[b] / (double)(nb[b] > 0 ? nb[b] : 1) - P_LO);
    }
    ds->stale_vend = vend;
    ds->stale_vmean = vsum / (double)H;
    ds->stale_ratiodev = rdev_sum / ((double)H * (double)B);

    free(nb); free(kb); free(stale); free(ids); free(pool); free(ins);
}

/* ------------------------------------------------------------------ */
/* main self-test                                                      */
/* ------------------------------------------------------------------ */

int main(int argc, char** argv) {
    if (argc >= 2 && strcmp(argv[1], "--fingerprint") == 0)
        return fingerprint_mode();

    /* ---- original scaffold checks ---- */
    check("far_denser", density(0.1, 10.0, 500.0) > density(0.1, 1.0, 500.0));
    check("ratio_pos", density(0.1, 5.0, 500.0) > 0.0);
    check("d_bad", density(0.0, 1.0, 500.0) < 0.0);
    check("keep", keep(1000, 0.5) == 500);
    check("keep_min", keep(1, 0.001) == 1);
    check("k_bad", keep(0, 0.5) == -1);

    /* ---- 1. transition bandwidth from the rate budget ---- */
    double frame_step = V_CAM / FPS;                    /* 0.1 m/frame */
    int t_frames = (int)lround(W_DESIGN / frame_step);  /* 100 */
    double q_used = (double)(N_HI - N_LO) / (double)t_frames;
    double W_calc = (double)(N_HI - N_LO) / RATE_Q * frame_step;
    printf("METRIC frame_step_m=%.4f\n", frame_step);
    printf("METRIC bandwidth_frames=%d\n", t_frames);
    printf("METRIC rate_per_frame=%.3f\n", q_used);
    printf("METRIC bandwidth_W_m=%.3f\n", W_calc);
    check("bw_formula_matches_design", near_rel(W_calc, W_DESIGN, 1e-9));
    check("bw_frames_100", t_frames == T_FRAMES);
    check("rate_budget_50", near_rel(q_used, RATE_Q, 1e-9));
    check("hardcut_jump_is_5000", (N_HI - N_LO) == 5000);
    /* band is centred on the old hard threshold D0: d_k = D0-W/2 + k*v/fps */
    double d_start = D0 - W_calc / 2.0;
    double d_end = D0 + W_calc / 2.0;
    printf("METRIC band_threshold_D0_m=%.1f band_start_m=%.2f band_end_m=%.2f "
           "frame_distance_m=%.3f\n", D0, d_start, d_end, frame_step);
    check("band_straddles_threshold",
          fabs((d_start + d_end) / 2.0 - D0) < 1e-9 &&
          near_rel(d_end - d_start, W_calc, 1e-9) &&
          near_rel(frame_step, V_CAM / FPS, 1e-12));

    /* ---- 2. Monte-Carlo bandwidth + per-frame rate over seeds ---- */
    double* qsamples = (double*)malloc((size_t)R_SEEDS * sizeof(double));
    double* drops = (double*)malloc((size_t)R_SEEDS * sizeof(double));
    double w_sum = 0.0, drop_sum = 0.0;
    Inst* ins = (Inst*)malloc((size_t)N_HI * sizeof(Inst));
    for (int s = 0; s < R_SEEDS; s++) {
        uint64_t seed = SEED0 + (uint64_t)s * 7919ULL;
        build_scenario(seed, ins);
        double* tv = (double*)malloc((size_t)(N_HI) * sizeof(double));
        int nrem = 0;
        for (int i = 0; i < N_HI; i++)
            if (ins[i].u < CMAX) tv[nrem++] = 2.0 * ins[i].u;  /* t_i in [0,1] */
        qsort(tv, (size_t)nrem, sizeof(double), cmp_double);
        int i10 = (int)(0.1 * (double)(nrem - 1));
        int i90 = (int)(0.9 * (double)(nrem - 1));
        double w1090 = (tv[i90] - tv[i10]) / 0.8 * W_calc;
        qsamples[s] = w1090;
        w_sum += w1090;
        int kend = fixed_kept_total(ins, N_HI, T_FRAMES);
        drops[s] = (double)(N_HI - kend) / (double)T_FRAMES;
        drop_sum += drops[s];
        free(tv);
    }
    double W_mc = w_sum / (double)R_SEEDS;
    double drop_mc = drop_sum / (double)R_SEEDS;
    double wvar = 0.0;
    for (int s = 0; s < R_SEEDS; s++) { double d = qsamples[s] - W_mc; wvar += d * d; }
    printf("METRIC bandwidth_W_mc_m=%.3f std=%.4f\n", W_mc, sqrt(wvar / R_SEEDS));
    printf("METRIC transition_mean_drop_mc=%.2f blades_per_frame\n", drop_mc);
    check("bw_mc_within_20pct", near_rel(W_mc, W_calc, 0.20));
    check("mean_drop_within_20pct", near_rel(drop_mc, RATE_Q, 0.20));
    free(qsamples); free(drops);

    /* ---- 3. block variance curve: analytic vs Monte Carlo ---- */
    static const int grids[] = { 6, 8, 10, 11, 12, 15, 16 };
    int ngrid = (int)(sizeof(grids) / sizeof(grids[0]));
    int* kf = NULL;
    for (int gi = 0; gi < ngrid; gi++) {
        int m = grids[gi], B = m * m;
        kf = (int*)malloc((size_t)B * sizeof(int));
        int* ks = (int*)malloc((size_t)B * sizeof(int));
        double vf_sum = 0.0, vs_sum = 0.0;
        long tf_sum = 0, ts_sum = 0;
        for (int s = 0; s < R_SEEDS; s++) {
            uint64_t seed = SEED0 + (uint64_t)s * 7919ULL;
            build_scenario(seed, ins);
            assign_blocks(ins, N_HI, m);
            fixed_block_counts(ins, N_HI, B, T_FRAMES, kf);
            vf_sum += block_variance(kf, B, NULL);
            int tf = 0; for (int b = 0; b < B; b++) tf += kf[b]; tf_sum += tf;

            Item* pool = (Item*)malloc((size_t)N_HI * sizeof(Item));
            Group* g = build_groups(ins, N_HI, m, pool);
            strat_block_counts(g, B, T_FRAMES, ks);
            vs_sum += block_variance(ks, B, NULL);
            int ts = 0; for (int b = 0; b < B; b++) ts += ks[b]; ts_sum += ts;
            free(g); free(pool);
        }
        double vf_m = vf_sum / R_SEEDS, vs_m = vs_sum / R_SEEDS;
        double vf_p = var_fixed_pred(B, P_LO), vs_p = var_strat_pred(B, P_LO);
        printf("VARCURVE m=%2d B=%4d VF_pred=%8.2f VF_mc=%8.2f (err %4.1f%%) "
               "VS_pred=%8.2f VS_mc=%8.2f (err %4.1f%%) totF=%.0f totS=%.0f\n",
               m, B, vf_p, vf_m, 100.0 * fabs(vf_m - vf_p) / vf_p,
               vs_p, vs_m, 100.0 * fabs(vs_m - vs_p) / vs_p,
               (double)tf_sum / R_SEEDS, (double)ts_sum / R_SEEDS);
        if (B == B_DESIGN) {
            printf("METRIC var_fixed_B100_mc=%.2f var_strat_B100_mc=%.2f\n", vf_m, vs_m);
            check("var_fixed_B100_model_mc", near_rel(vf_m, vf_p, 0.20));
            check("var_strat_B100_model_mc", near_rel(vs_m, vs_p, 0.20));
        }
        if (B == B_CMP) {
            printf("METRIC var_fixed_B121_pred=%.2f var_fixed_B121_mc=%.2f\n", vf_p, vf_m);
            printf("METRIC var_strat_B121_pred=%.2f var_strat_B121_mc=%.2f\n", vs_p, vs_m);
            check("var_fixed_B121_model_mc", near_rel(vf_m, vf_p, 0.20));
            check("var_strat_B121_model_mc", near_rel(vs_m, vs_p, 0.20));
            check("strat_B121_meets_U", vs_m <= U_BOUND + 1e-9);
            check("fixed_B121_over_U", vf_m > U_BOUND);
        }
        if (B == 144 || B == 225) {
            check(B == 144 ? "var_fixed_B144_model_mc" : "var_fixed_B225_model_mc",
                  near_rel(vf_m, vf_p, 0.20));
            check(B == 144 ? "var_strat_B144_model_mc" : "var_strat_B225_model_mc",
                  near_rel(vs_m, vs_p, 0.20));
        }
        free(kf); free(ks);
    }
    free(ins);

    /* ---- 4. block count required for the unevenness upper bound U ---- */
    int Bf_req = min_blocks_for_bound(U_BOUND, 0);
    int Bs_req = min_blocks_for_bound(U_BOUND, 1);
    printf("METRIC U_bound_blades2=%.2f\n", U_BOUND);
    printf("METRIC blocks_required_fixed=%d (V=%.2f at B)\n", Bf_req,
           var_fixed_pred(Bf_req, P_LO));
    printf("METRIC blocks_required_strat=%d (V=%.2f at B)\n", Bs_req,
           var_strat_pred(Bs_req, P_LO));
    printf("METRIC deploy_grid_m=%d blocks=%d strat_V_deploy_pred=%.2f\n",
           M_CMP, B_CMP, var_strat_pred(B_CMP, P_LO));
    check("blocks_fixed_req_200", Bf_req == 200);
    check("blocks_strat_req_100", Bs_req == 100);
    /* the two headline numbers (W and U) are self-consistent within 20%:
       the strat design point Bs_req sits exactly on the U bound */
    check("U_matches_strat_design_within_20pct",
          near_rel(var_strat_pred(Bs_req, P_LO), U_BOUND, 0.20));

    /* ---- 5. determinism: same seed -> identical kept sets ---- */
    Inst* a = (Inst*)malloc((size_t)N_HI * sizeof(Inst));
    Inst* b = (Inst*)malloc((size_t)N_HI * sizeof(Inst));
    unsigned char* ka = (unsigned char*)malloc((size_t)N_HI);
    unsigned char* kb2 = (unsigned char*)malloc((size_t)N_HI);
    Item* poolA = (Item*)malloc((size_t)N_HI * sizeof(Item));
    Item* poolB = (Item*)malloc((size_t)N_HI * sizeof(Item));
    build_scenario(SEED0, a); assign_blocks(a, N_HI, M_DESIGN);
    build_scenario(SEED0, b); assign_blocks(b, N_HI, M_DESIGN);

    fixed_keep_flags(a, N_HI, T_FRAMES, ka);
    fixed_keep_flags(b, N_HI, T_FRAMES, kb2);
    check("repro_fixed_set_equal", memcmp(ka, kb2, (size_t)N_HI) == 0);
    uint64_t fp_fixed = fnv1a_kept(ka, N_HI);
    int fc = 0; for (int i = 0; i < N_HI; i++) fc += ka[i];

    Group* ga = build_groups(a, N_HI, M_DESIGN, poolA);
    Group* gb = build_groups(b, N_HI, M_DESIGN, poolB);
    strat_keep_flags(ga, poolA, B_DESIGN, N_HI, T_FRAMES, ka);
    strat_keep_flags(gb, poolB, B_DESIGN, N_HI, T_FRAMES, kb2);
    check("repro_strat_set_equal", memcmp(ka, kb2, (size_t)N_HI) == 0);
    uint64_t fp_strat = fnv1a_kept(ka, N_HI);
    int sc = 0; for (int i = 0; i < N_HI; i++) sc += ka[i];
    printf("METRIC fp_fixed_count=%d fp_fixed=0x%016llx\n", fc, (unsigned long long)fp_fixed);
    printf("METRIC fp_strat_count=%d fp_strat=0x%016llx\n", sc, (unsigned long long)fp_strat);

    Inst* c = (Inst*)malloc((size_t)N_HI * sizeof(Inst));
    unsigned char* kc = (unsigned char*)malloc((size_t)N_HI);
    build_scenario(SEED0 + 1, c); assign_blocks(c, N_HI, M_DESIGN);
    fixed_keep_flags(c, N_HI, T_FRAMES, kc);
    check("seed_changes_fingerprint", fnv1a_kept(kc, N_HI) != fp_fixed);
    free(c); free(kc);

    /* ---- 6. flicker: per-frame re-random vs fixed keys ---- */
    Rng rng = { 0xF1C3E123ULL };
    unsigned char* prevr = (unsigned char*)malloc((size_t)N_HI);
    unsigned char* curr = (unsigned char*)malloc((size_t)N_HI);
    for (int i = 0; i < N_HI; i++) prevr[i] = rng_uniform(&rng) < 0.5 ? 1 : 0;
    long toggles = 0; int FR = 200;
    for (int fr = 0; fr < FR; fr++) {
        for (int i = 0; i < N_HI; i++) curr[i] = rng_uniform(&rng) < 0.5 ? 1 : 0;
        for (int i = 0; i < N_HI; i++) toggles += (curr[i] != prevr[i]);
        memcpy(prevr, curr, (size_t)N_HI);
    }
    double naive_rate = (double)toggles / ((double)FR * (double)N_HI);
    printf("METRIC naive_reroll_toggle_rate=%.4f (expect ~0.5)\n", naive_rate);
    check("naive_reroll_flickers", naive_rate > 0.30);
    fixed_keep_flags(a, N_HI, T_FRAMES / 2, ka);
    fixed_keep_flags(b, N_HI, T_FRAMES / 2, kb2);
    check("fixed_key_stationary_stable", memcmp(ka, kb2, (size_t)N_HI) == 0);
    free(prevr); free(curr);

    /* ---- 7. monotone removal along the traversal, no reappearance ---- */
    unsigned char* histF = (unsigned char*)malloc((size_t)N_HI * (size_t)(T_FRAMES + 1));
    unsigned char* histS = (unsigned char*)malloc((size_t)N_HI * (size_t)(T_FRAMES + 1));
    int prevKf = N_HI, prevKs = N_HI, monoF = 1, monoS = 1;
    int maxDropF = 0; int drop_sum0 = 0;
    for (int k = 0; k <= T_FRAMES; k++) {
        fixed_keep_flags(a, N_HI, k, ka);
        int Kf = 0;
        for (int i = 0; i < N_HI; i++) { histF[(size_t)k * N_HI + i] = ka[i]; Kf += ka[i]; }
        if (k > 0) {
            int drop = prevKf - Kf;
            drop_sum0 += drop;
            if (drop > maxDropF) maxDropF = drop;
            if (Kf > prevKf) monoF = 0;
        }
        prevKf = Kf;

        strat_keep_flags(ga, poolA, B_DESIGN, N_HI, k, ka);
        int Ks = 0;
        for (int i = 0; i < N_HI; i++) { histS[(size_t)k * N_HI + i] = ka[i]; Ks += ka[i]; }
        if (k > 0 && Ks > prevKs) monoS = 0;
        prevKs = Ks;
    }
    long reappearF = 0, reappearS = 0;
    for (int i = 0; i < N_HI; i++)
        for (int k = 1; k <= T_FRAMES; k++) {
            if (!histF[(size_t)(k - 1) * N_HI + i] && histF[(size_t)k * N_HI + i]) reappearF++;
            if (!histS[(size_t)(k - 1) * N_HI + i] && histS[(size_t)k * N_HI + i]) reappearS++;
        }
    printf("METRIC traversal_seed0 fixed_end=%d strat_end=%d mean_drop=%.2f max_drop=%d\n",
           prevKf, prevKs, (double)drop_sum0 / T_FRAMES, maxDropF);
    check("fixed_traversal_monotone", monoF);
    check("strat_traversal_monotone", monoS);
    check("fixed_instance_removed_once", reappearF == 0);
    check("strat_instance_removed_once", reappearS == 0);
    free(histF); free(histS);

    /* per-block quota ratio at band end */
    int* qb = (int*)malloc((size_t)B_DESIGN * sizeof(int));
    strat_block_counts(ga, B_DESIGN, T_FRAMES, qb);
    int ratio_ok = 1;
    for (int b = 0; b < B_DESIGN; b++) {
        int n = ga[b].n;
        double ratio = (double)qb[b] / (double)(n > 0 ? n : 1);
        if (fabs(ratio - P_LO) > 1.5 / (double)(n > 0 ? n : 1) + 1e-12) ratio_ok = 0;
    }
    check("strat_block_ratio_exact", ratio_ok);
    free(qb);

    /* ---- 8. implementation cost (measured) + unevenness/cost ranking ---- */
    double* samp = (double*)malloc((size_t)N_REP_TIME * sizeof(double));
    /* fixed: full 101-frame transition producing per-instance flags */
    for (int r = 0; r < N_REP_TIME; r++) {
        double t0 = now_ns();
        for (int k = 0; k <= T_FRAMES; k++) fixed_keep_flags(a, N_HI, k, ka);
        samp[r] = now_ns() - t0;
    }
    double cost_f_ns = median_ns(samp, N_REP_TIME);
    /* stratified frame updates over the whole transition */
    Group* gcmp = build_groups(a, N_HI, M_CMP, poolA);
    for (int r = 0; r < N_REP_TIME; r++) {
        double t0 = now_ns();
        for (int k = 0; k <= T_FRAMES; k++)
            strat_keep_flags(gcmp, poolA, B_CMP, N_HI, k, ka);
        samp[r] = now_ns() - t0;
    }
    double cost_s_frames_ns = median_ns(samp, N_REP_TIME);
    free(gcmp);
    /* stratified setup: grid assignment + per-block sort, median of reps */
    for (int r = 0; r < N_REP_TIME; r++) {
        double t0 = now_ns();
        Group* gg = build_groups(a, N_HI, M_CMP, poolA);
        samp[r] = now_ns() - t0;
        free(gg);
    }
    double cost_s_setup_ns = median_ns(samp, N_REP_TIME);

    double cost_f_us = cost_f_ns / 1000.0;
    double cost_s_us = cost_s_setup_ns / 1000.0 + cost_s_frames_ns / 1000.0;
    /* unevenness at the common 11x11 grid: use the MC means measured above
       (recompute compactly here from a fresh small MC is unnecessary; the
       VARCURVE B=121 values were printed; recompute means into locals by
       running one more averaged pass is avoided: reuse via quick R=16) */
    double vf121 = 0.0, vs121 = 0.0;
    for (int s = 0; s < 16; s++) {
        uint64_t seed = SEED0 + (uint64_t)s * 7919ULL;
        Inst* tmp = (Inst*)malloc((size_t)N_HI * sizeof(Inst));
        build_scenario(seed, tmp); assign_blocks(tmp, N_HI, M_CMP);
        int* kf = (int*)malloc((size_t)B_CMP * sizeof(int));
        int* ks = (int*)malloc((size_t)B_CMP * sizeof(int));
        fixed_block_counts(tmp, N_HI, B_CMP, T_FRAMES, kf);
        vf121 += block_variance(kf, B_CMP, NULL);
        Item* pl = (Item*)malloc((size_t)N_HI * sizeof(Item));
        Group* gg = build_groups(tmp, N_HI, M_CMP, pl);
        strat_block_counts(gg, B_CMP, T_FRAMES, ks);
        vs121 += block_variance(ks, B_CMP, NULL);
        free(gg); free(pl); free(ks); free(kf); free(tmp);
    }
    vf121 /= 16.0; vs121 /= 16.0;
    double score_f = vf121 / cost_f_us;          /* unevenness per cost unit */
    double score_s = vs121 / cost_s_us;
    printf("METRIC cost_f_setup_us=0.00 cost_f_transition_us=%.2f\n", cost_f_us);
    printf("METRIC cost_s_setup_us=%.2f cost_s_transition_us=%.2f total=%.2f\n",
           cost_s_setup_ns / 1000.0, cost_s_frames_ns / 1000.0, cost_s_us);
    printf("METRIC uneven_B121_fixed=%.2f strat=%.2f\n", vf121, vs121);
    printf("METRIC rank_score_fixed=%.4f rank_score_strat=%.4f (V/C, lower better)\n",
           score_f, score_s);
    const char* winner = score_s < score_f ? "stratified" : "fixed";
    printf("RANK static: 1=%s(%.4f) 2=%s(%.4f) winner=%s\n",
           score_s < score_f ? "stratified" : "fixed",
           fmin(score_f, score_s),
           score_s < score_f ? "fixed" : "stratified",
           fmax(score_f, score_s), winner);
    printf("METRIC rank_static_winner=%s\n", winner);
    check("rank_static_strat_lower_V_over_C", score_s < score_f);
    check("costs_positive", cost_f_us > 0.0 && cost_s_us > 0.0);

    free(samp); free(ga); free(gb); free(poolA); free(poolB);
    free(ka); free(kb2); free(a); free(b);

    /* ---- 9. dynamic generation counter-example ---- */
    DynStats ds;
    memset(&ds, 0, sizeof(ds));
    run_dynamic(&ds);
    run_dynamic_stale(&ds);
    double dyn_score_f = ds.f_vmean / (ds.f_ns / 1000.0);
    double dyn_score_s = ds.s_vmean / (ds.s_rebuild_ns / 1000.0);
    printf("METRIC dyn_f_vmean=%.2f spurious_flips=%ld update_us=%.2f score=%.4f\n",
           ds.f_vmean, ds.f_flips, ds.f_ns / 1000.0, dyn_score_f);
    printf("METRIC dyn_s_rebuild_vmean=%.2f evictions=%ld rebuild_us=%.2f score=%.4f\n",
           ds.s_vmean, ds.s_evictions, ds.s_rebuild_ns / 1000.0, dyn_score_s);
    printf("METRIC dyn_s_stale_vend=%.2f vmean=%.2f ratio_dev=%.4f (U=%.1f)\n",
           ds.stale_vend, ds.stale_vmean, ds.stale_ratiodev, U_BOUND);
    double dyn_cost_ratio = ds.s_rebuild_ns / (ds.f_ns > 0 ? ds.f_ns : 1.0);
    printf("METRIC dyn_rebuild_vs_fixed_cost_ratio=%.1fx per-frame rebuild is "
           "O(N log n_b) vs fixed O(N)\n", dyn_cost_ratio);
    printf("METRIC dyn_choice=fixed_stateless_under_churn (stratified only stays "
           "valid with per-frame rebuild; stale blocks violate U)\n");
    check("dyn_f_zero_spurious_flips", ds.f_flips == 0);
    check("dyn_s_rebuild_evictions_manifest", ds.s_evictions > 100);
    check("dyn_s_stale_breaks_U_bound", ds.stale_vend > U_BOUND && ds.stale_ratiodev > 0.05);
    check("dyn_s_rebuild_costlier", ds.s_rebuild_ns > ds.f_ns);
    check("dyn_rebuild_cost_ratio_gt_20x", dyn_cost_ratio > 20.0);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
