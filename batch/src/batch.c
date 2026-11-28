/* batch: grass draw batching, material-state sorting and index reorg period.
 *
 * Draw calls:   D = sum_g ceil(N_g / S)
 * Reorg cost:   C = c_i * N_vis              (sum of blades per batch)
 * Cull saving:  B = c_d * N_culled
 * Reorg period: P = ceil( C / (0.1 * B) )
 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979
#endif

/* Largest batch that fits one vertex buffer and the index range.
   A 16-bit index can address 65536 vertices, not an unlimited index count. */
static int batch_threshold(int vbo_bytes, int bytes_per_vertex, int verts_per_blade,
                           int max_vertices, int* out) {
    if (!out) return -1;
    if (vbo_bytes <= 0 || bytes_per_vertex <= 0 || verts_per_blade <= 0 ||
        max_vertices <= 0) return -2;
    int by_vbo = vbo_bytes / (bytes_per_vertex * verts_per_blade);
    int by_index = max_vertices / verts_per_blade;
    int s = by_vbo < by_index ? by_vbo : by_index;
    if (s <= 0) return -3;
    *out = s;
    return 0;
}

static int ceil_div(int n, int d) {
    if (d <= 0) return -1;
    if (n <= 0) return 0;
    return (n + d - 1) / d;
}

/* Draw calls, one per batch, across all material states. */
static int plan_draw_calls(const int* group_blades, int groups, int batch_size, int* out) {
    if (!group_blades || !out) return -1;
    if (groups <= 0 || batch_size <= 0) return -2;
    int total = 0;
    for (int i = 0; i < groups; i++) {
        if (group_blades[i] < 0) return -3;
        int b = ceil_div(group_blades[i], batch_size);
        if (b < 0) return -3;
        total += b;
    }
    *out = total;
    return 0;
}

/* Sort batches by (texture, shader) and give each state one persistent
   vertex buffer: batches inside a state are sub-range draws, so state
   changes happen only at the G-1 group boundaries. */
static int min_state_switches(int groups) {
    if (groups < 0) return -1;
    if (groups <= 1) return 0;
    return 3 * (groups - 1);
}

/* Baseline: every batch owns its vertex buffer, so the buffer changes
   on every boundary even when texture and shader do not. */
static int naive_state_switches(int batches) {
    if (batches < 0) return -1;
    if (batches <= 1) return 0;
    return 3 * (batches - 1);
}

/* Reordering indices costs one pass over the blades in every batch,
   so the total is proportional to the visible blade count. */
static double reorg_cost_ns(int visible_blades, double ns_per_blade) {
    if (visible_blades < 0 || ns_per_blade <= 0.0) return -1.0;
    return (double)visible_blades * ns_per_blade;
}

/* Time saved per frame by not submitting the culled blades. */
static double cull_benefit_ns(int culled_blades, double ns_per_blade) {
    if (culled_blades < 0 || ns_per_blade <= 0.0) return -1.0;
    return (double)culled_blades * ns_per_blade;
}

/* Amortised reorg cost C/P must stay under budget_frac of the per-frame
   culling saving: C/P <= f*B  =>  P >= C/(f*B). */
static int reorg_period_frames(double cost_ns, double benefit_ns, double budget_frac,
                               int* out) {
    if (!out) return -1;
    if (cost_ns < 0.0 || benefit_ns <= 0.0 || budget_frac <= 0.0) return -2;
    double p = cost_ns / (budget_frac * benefit_ns);
    int frames = (int)ceil(p);
    if (frames < 1) frames = 1;
    *out = frames;
    return 0;
}

static double reorg_ratio(double cost_ns, double benefit_ns, int period_frames) {
    if (benefit_ns <= 0.0 || period_frames <= 0) return -1.0;
    return cost_ns / (benefit_ns * (double)period_frames);
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* scenario */
    const double density = 200.0;      /* blades per m^2 */
    const double view_radius = 50.0;   /* m, also the streamed field radius */
    const double fov = M_PI / 3.0;     /* 60 degrees horizontal */
    const int vbo_bytes = 1024 * 1024; /* per-batch vertex budget */
    const int bytes_per_vertex = 32;
    const int verts_per_blade = 4;     /* one quad per blade */
    const int max_vertices = 65536;    /* 16-bit indices */
    const int groups = 4;              /* 2 textures x 2 LOD shaders */
    const double reorder_ns = 11.0;    /* index reorder per blade */
    const double draw_ns = 4.0;        /* vertex/index work per blade if drawn */
    const double budget_frac = 0.10;
    const double fps = 60.0;

    int s = 0;
    check("threshold_ok",
          batch_threshold(vbo_bytes, bytes_per_vertex, verts_per_blade, max_vertices, &s) == 0);
    check("threshold_value", s == 8192);

    int s_idx = 0;
    check("threshold_index_limited",
          batch_threshold(1 << 30, bytes_per_vertex, verts_per_blade, max_vertices, &s_idx) == 0 &&
          s_idx == 16384);
    check("threshold_too_small",
          batch_threshold(64, bytes_per_vertex, verts_per_blade, max_vertices, &s) == -3);

    double area_vis = 0.5 * view_radius * view_radius * fov;
    int visible = (int)(density * area_vis);
    int total = (int)(density * M_PI * view_radius * view_radius);
    int culled = total - visible;

    /* the four material states split the visible set evenly */
    int group_blades[4];
    int base = visible / groups, rem = visible % groups;
    for (int i = 0; i < groups; i++) group_blades[i] = base + (i < rem ? 1 : 0);

    int calls = 0;
    check("calls_ok", plan_draw_calls(group_blades, groups, s, &calls) == 0);
    check("calls_value", calls == 32);
    int g3[3] = { 0, 9000, 8192 };
    int c3 = 0;
    check("calls_ceil", plan_draw_calls(g3, 3, 8192, &c3) == 0 && c3 == 3);
    check("calls_bad_groups", plan_draw_calls(g3, 0, 8192, &c3) == -2);

    int switches = min_state_switches(groups);
    int naive = naive_state_switches(calls);
    check("switches_value", switches == 9);
    check("switches_sorted_fewer", switches * 10 < naive);
    check("switches_bad", min_state_switches(-1) == -1);

    double cost = reorg_cost_ns(visible, reorder_ns);
    double benefit = cull_benefit_ns(culled, draw_ns);
    int period = 0;
    check("period_ok", reorg_period_frames(cost, benefit, budget_frac, &period) == 0);
    check("period_value", period == 6);
    int p_unit = 0;
    check("period_rounds_up",
          reorg_period_frames(100.0, 100.0, 0.1, &p_unit) == 0 && p_unit == 10);
    check("period_bad", reorg_period_frames(-1.0, 100.0, 0.1, &p_unit) == -2);

    double ratio = reorg_ratio(cost, benefit, period);
    check("ratio_ok", ratio > 0.0);
    check("ratio_below_tenth", ratio < budget_frac);
    check("ratio_within_twenty_percent", fabs(ratio - budget_frac) <= 0.20 * budget_frac);
    check("ratio_value", fabs(ratio - 0.0916665) < 1e-4);

    printf("batch_threshold=%d\n", s);
    printf("batch_tile_m=%.2f\n", sqrt((double)s / density));
    printf("visible_blades=%d\n", visible);
    printf("draw_calls=%d\n", calls);
    printf("state_switches=%d\n", switches);
    printf("naive_state_switches=%d\n", naive);
    printf("reorg_cost_ms=%.4f\n", cost / 1e6);
    printf("cull_benefit_ms=%.4f\n", benefit / 1e6);
    printf("reorg_period_frames=%d\n", period);
    printf("reorg_period_ms=%.1f\n", (double)period * 1000.0 / fps);
    printf("reorg_ratio=%.4f\n", ratio);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
