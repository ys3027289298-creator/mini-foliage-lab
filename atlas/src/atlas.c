
/* atlas: grass texture-atlas waste, mip bleed, premultiplied alpha,
   and the packing gap needed to keep mip levels apart. */
#include <stdio.h>
#include <math.h>

typedef struct {
    int atlas_side;      /* square atlas, texels per side */
    int cell_w, cell_h;  /* per-blade cell, texels */
    float cover;         /* fraction of a cell covered by the blade, 0..1 */
} AtlasCfg;

/* blades that fit when neighbouring cells are separated by gap texels */
static int cells_packed(const AtlasCfg* c, int gap) {
    int px = c->cell_w + gap;
    int py = c->cell_h + gap;
    return (c->atlas_side / px) * (c->atlas_side / py);
}

/* wasted texel fraction: atlas area minus the covered blade texels */
static float waste_frac(const AtlasCfg* c, int n) {
    float atlas = (float)c->atlas_side * c->atlas_side;
    float used = (float)n * c->cell_w * c->cell_h * c->cover;
    return 1.0f - used / atlas;
}

/* mip levels of a square atlas, the 1x1 level included */
static int mip_levels(int side) {
    int k = 1;
    while (side > 1) { side >>= 1; k++; }
    return k;
}

/* luma of a linear-space RGB colour */
static float luma(float r, float g, float b) {
    return 0.2126f * r + 0.7152f * g + 0.0722f * b;
}

static float rgb_dist(float r1, float g1, float b1, float r2, float g2, float b2) {
    float dr = r1 - r2, dg = g1 - g2, db = b1 - b2;
    return sqrtf(dr * dr + dg * dg + db * db);
}

/* bleed into one filtered texel: colour difference times the foreign
   texel fraction w of the filter kernel */
static float bleed(float delta_c, float w) { return delta_c * w; }

/* error that survives alpha compositing: the kernel's mean alpha gates it */
static float composite_error(float alpha_bar, float delta_c, float w) {
    return alpha_bar * bleed(delta_c, w);
}

/* conservative guard gap for k clean mip levels: one full level-k
   box footprint, i.e. 2^k source texels */
static int min_gap(int k_guard) { return 1 << k_guard; }

/* first mip level whose box kernel reaches across a gap of g texels;
   the level-k half-width is 2^(k-1) source texels */
static int first_contam_level(int g) {
    if (g <= 0) return 1;
    int k = 1, reach = 1;
    while (reach <= g) { reach <<= 1; k++; }
    return k;
}

/* correct PMA blend over a black backdrop: alpha * luma.
   Keeping the straight-alpha SRC_ALPHA factor on PMA data gives alpha^2 * luma. */
static float pma_correct_luma(float a, float l) { return a * l; }
static float pma_wrong_luma(float a, float l) { return a * a * l; }
static float pma_bias_abs(float a, float l) { return a * (1.0f - a) * l; }

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* worked case: 1024x1024 RGBA8 atlas, 128x64 blade cells, 10% coverage */
    AtlasCfg cfg = { 1024, 128, 64, 0.10f };
    int atlas_area = cfg.atlas_side * cfg.atlas_side;

    check("mip_levels", mip_levels(1024) == 11);

    /* tight packing, no gap: 16 columns x 8 rows */
    int n0 = cells_packed(&cfg, 0);
    check("tight_count", n0 == 128);
    check("tight_waste", fabsf(waste_frac(&cfg, n0) - 0.90f) < 1e-5f);

    /* two blade colours at a shared cell boundary */
    float l1 = luma(0.30f, 0.55f, 0.15f);   /* own green blade */
    float l2 = luma(0.60f, 0.20f, 0.05f);   /* neighbour blade colour */
    float dc = fabsf(l1 - l2);
    check("luma_own", fabsf(l1 - 0.46797f) < 1e-4f);
    check("luma_neighbour", fabsf(l2 - 0.27421f) < 1e-4f);
    check("luma_delta", fabsf(dc - 0.19376f) < 1e-4f);
    check("rgb_delta", fabsf(rgb_dist(0.30f, 0.55f, 0.15f,
                                      0.60f, 0.20f, 0.05f) - 0.47170f) < 1e-4f);

    /* level-1 2x2 box kernel on the silhouette: 1 foreign texel,
       1 covered texel (alpha 1), 2 empty texels */
    float w = 0.25f, alpha_bar = 0.25f;
    check("bleed_l1", fabsf(bleed(dc, w) - 0.04844f) < 1e-4f);
    check("composite_l1", fabsf(composite_error(alpha_bar, dc, w) - 0.01211f) < 1e-4f);
    /* worst-case kernel: half foreign, mean alpha 1/2 */
    check("composite_worst", fabsf(composite_error(0.5f, 1.0f, 0.5f) - 0.25f) < 1e-5f);

    /* guard gaps for 2 / 4 / 8 clean mip levels */
    check("gap_k2", min_gap(2) == 4);
    check("gap_k4", min_gap(4) == 16);
    check("gap_k8", min_gap(8) == 256);
    check("contam_tight", first_contam_level(0) == 1);
    check("contam_g1", first_contam_level(1) == 2);
    check("contam_g4", first_contam_level(4) == 4);
    check("contam_g16", first_contam_level(16) == 6);
    check("contam_g256", first_contam_level(256) == 10);

    /* packing and waste at each tier */
    int n1 = cells_packed(&cfg, 1);
    int n2 = cells_packed(&cfg, min_gap(2));
    int n4 = cells_packed(&cfg, min_gap(4));
    int n8 = cells_packed(&cfg, min_gap(8));
    check("pma_count", n1 == 105);
    check("tier2_count", n2 == 105);
    check("tier4_count", n4 == 84);
    check("tier8_count", n8 == 6);
    check("tier2_waste", fabsf(waste_frac(&cfg, n2) - 0.91797f) < 1e-4f);
    check("tier4_waste", fabsf(waste_frac(&cfg, n4) - 0.93438f) < 1e-4f);
    check("tier8_waste", fabsf(waste_frac(&cfg, n8) - 0.99531f) < 1e-4f);

    /* PMA blend bias: zero at alpha 0 and 1, peaks at alpha 0.5 */
    check("pma_bias_edges", pma_bias_abs(1.0f, l1) == 0.0f);
    check("pma_bias_peak", fabsf(pma_bias_abs(0.5f, l1) - 0.25f * l1) < 1e-6f);
    check("pma_wrong_dark", pma_wrong_luma(0.5f, l1) < pma_correct_luma(0.5f, l1));
    /* mean absolute bias over a linear alpha ramp: luma * integral a(1-a) = luma/6 */
    float sum = 0.0f;
    int steps = 1000;
    for (int i = 1; i <= steps; i++)
        sum += pma_bias_abs((float)i / (float)steps, l1);
    check("pma_bias_mean", fabsf(sum / steps - l1 / 6.0f) < 1e-3f);

    printf("\n%-22s %6s %8s %8s %12s\n", "layout", "gap", "blades", "waste", "first_bad_mip");
    struct { const char* tag; int gap; } rows[] = {
        { "tight (no guard)", 0 },
        { "PMA, bilinear only", 1 },
        { "guard 2 mip levels", min_gap(2) },
        { "guard 4 mip levels", min_gap(4) },
        { "guard 8 mip levels", min_gap(8) },
    };
    for (int i = 0; i < 5; i++) {
        int n = cells_packed(&cfg, rows[i].gap);
        printf("%-22s %6d %8d %7.2f%% %12d\n", rows[i].tag, rows[i].gap, n,
               100.0f * waste_frac(&cfg, n), first_contam_level(rows[i].gap));
    }
    printf("\natlas=%dx%d RGBA8 mip_bytes=%d (4/3 rule), mip_levels=%d\n",
           cfg.atlas_side, cfg.atlas_side, atlas_area * 4 * 4 / 3,
           mip_levels(cfg.atlas_side));

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
