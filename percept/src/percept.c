/* percept: 可进入草地的三条路，可察觉性量化与选型。
 *
 * 三条路：
 *   geometry  全部实例化草叶，跑完整弯曲与阴影
 *   material  一张地面材质，只在近处补少量几何
 *   parallax  近处几何 + 远处材质，中间用带高度的材质做假几何
 *
 * 差别不在性能而在玩家能不能察觉。两个可察觉量，均归一到 0..1：
 *
 *   E  俯视角边缘锐度
 *      叶尖在屏幕上的投影宽度 与 材质边缘被过滤弥散后的宽度 之比。
 *      几何：E_geo(d) = clamp( w / (d*theta), 0, 1 )
 *            w 叶宽(m)，d 距离(m)，theta 每像素张角(rad/px)。
 *            w/(d*theta) 就是叶尖投影的像素宽度；>=1 即实心锐边。
 *      材质：E_mat(d) = w / (w + B*d*theta)
 *            同一叶尖在纹理里被 B 个像素的 mip/各向异性过滤抹开，
 *            弥散宽 B*d*theta(m) 随距离线性变大，所以越远越糊。
 *      假几何：E_par(d) = E_mat + PAR_GAIN*(E_geo - E_mat)
 *            高度图能补回一部分剪影，补不回全部。
 *
 *   S  跑动摆动错落度
 *      相邻叶片相位差的方差，归一到满错落 pi/2。
 *      几何：S_geo(d,v,alpha) = clamp( omega*v*d*sin(alpha) / (c*pi/2), 0, 1 )
 *            omega 角频率，v 跑速，alpha 视线与风向夹角。
 *            错落来自流速剪切：正对风向跑 alpha=0 时零错落，斜着跑才有相位梯度。
 *      材质/假几何：S = 0
 *            贴图整体平移，全场同一相位；没有逐株可摆的实例。
 *
 * 每条路的“察觉亏损”（0 表示与几何无差别）：
 *   E_deficit(route) = (1 - E_route) * phi(h)
 *       phi(h) = 1 + CROUCH_GAIN*(1 - h/H_STAND)
 *       蹲下后叶尖剪影占屏更多，同样的锐度差更显眼。
 *   S_deficit(route) = S_ref - S_route,  S_ref = S_geo
 *   可察觉度 P = max(E_deficit, S_deficit)
 *   任一项超过阈值 TAU 该路就露馅 —— 取 max 而不是平均，
 *   因为边缘和错落是两种独立的破绽，各自都能被单独看见。
 *
 * 第三条路的代价：三层边界会露，露的方式是密度突变。
 *   两处边界，两层名义密度 D_high -> D_low:
 *       J = (D_high - D_low) / D_high          （归一化密度差）
 *   过渡宽度必须把 J 摊到足够多像素，宽度与 J、屏幕覆盖率 cov 成正比，
 *   与边界梯度阈值 GRAD_TAU(1/m) 成反比：
 *       W = J * cov / GRAD_TAU
 *       cov_b = D_REF / D_b                     （近处为 1，远处更小）
 *   近处边界覆盖率更高、更显眼，所以 W 更宽；远处覆盖率按距离反比缩小，
 *   宽度随之缩短。可窄到多少由 J 和覆盖率共同决定：
 *       W_far/W_near = (J_far/J_near)*(cov_far/cov_near)
 *   若两层 J 相等，比值恰为 cov 之比；J 也变小时会更窄。
 *   所以“远处窄一半”是仅计覆盖率的保守上限，不是必须的宽度。
 *
 * 四条判据：E、S（可察觉），M 内存(KB/m^2)、P 植株数(株/m^2)（代价）。
 */

#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* ---- 场景常量（改这里即可重算全部结论） ---- */
#define PIXEL_RAD     0.001f     /* theta: 每像素张角 */
#define D_REF         2.0f       /* 近处边界距离(m)，也是覆盖率基准 */
#define D_FAR         4.0f       /* 远处边界距离(m)，恰为 D_REF 的两倍 */
#define BLADE_W       0.02f      /* 叶宽(m) */
#define BLADE_S       0.05f      /* 株距(m)，仅用于密度参考 */
#define MAT_BLUR_PX   3.0f       /* 材质边缘弥散宽(px) */
#define PAR_GAIN      0.35f      /* 假几何补回的剪影比例 */
#define OMEGA         12.566f    /* 摆动角频率(rad/s) */
#define COH_SPEED     6.0f       /* 几何摆动的相干传播速度(m/s) */
#define V_SLOW        0.2f       /* 慢走(m/s) */
#define V_FAST        2.0f       /* 快跑(m/s) */
#define SIN_A         0.70710678f/* 斜看 45 度 */
#define H_STAND       0.9f       /* 站立眼高(m) */
#define H_CROUCH      0.4f       /* 蹲下眼高(m) */
#define CROUCH_GAIN   2.4f       /* 蹲下对边缘差的放大系数 */
#define TAU           0.5f       /* 路线可察觉阈值，无量纲 */
#define GRAD_TAU      10.0f      /* 边界密度梯度可察觉阈值，单位 1/m */

/* 三层名义密度（株/等效株 每平米） */
#define D_NEAR        2000.0f
#define D_FAKE        500.0f
#define D_MAT         250.0f

/* 代价判据 */
#define MEM_GEO_KB    16.0f      /* 实例 + 弯曲/阴影数据 KB/m^2 */
#define MEM_PAR_KB    2.0f       /* 高度图材质 KB/m^2 */
#define MEM_MAT_KB    0.5f       /* 平坦地面材质 KB/m^2 */

typedef enum {
    ROUTE_MATERIAL = 0,          /* 最便宜 */
    ROUTE_PARALLAX = 1,
    ROUTE_GEOMETRY = 2,          /* 最贵，感知基准 */
    ROUTE_COUNT = 3
} Route;

static const char* route_name(Route r) {
    switch (r) {
        case ROUTE_MATERIAL: return "material";
        case ROUTE_PARALLAX: return "parallax";
        case ROUTE_GEOMETRY: return "geometry";
        default: return "?";
    }
}

static float clamp01(float x) {
    if (x < 0.0f) return 0.0f;
    if (x > 1.0f) return 1.0f;
    return x;
}

/* E：俯视边缘锐度 */
static float edge_geo(float d) {
    if (d <= 0.0f) return -1.0f;
    return clamp01(BLADE_W / (d * PIXEL_RAD));
}

static float edge_mat(float d) {
    if (d <= 0.0f) return -1.0f;
    return BLADE_W / (BLADE_W + MAT_BLUR_PX * d * PIXEL_RAD);
}

static float edge_par(float d) {
    float g = edge_geo(d), m = edge_mat(d);
    if (g < 0.0f || m < 0.0f) return -1.0f;
    return m + PAR_GAIN * (g - m);
}

/* S：跑动摆动错落度 */
static float stagger_geo(float d, float v, float sin_alpha) {
    if (d <= 0.0f || v < 0.0f) return -1.0f;
    float phase = OMEGA * v * d * sin_alpha / COH_SPEED;
    return clamp01(phase / (M_PI * 0.5f));
}

/* 蹲下 / 站立对边缘差的放大 */
static float crouch_gain(float eye_height) {
    if (eye_height <= 0.0f) return -1.0f;
    return 1.0f + CROUCH_GAIN * (1.0f - eye_height / H_STAND);
}

static float e_deficit(Route route, float d, float eye_height) {    float g = edge_geo(d), e;
    float k = crouch_gain(eye_height);
    if (k < 0.0f) return -1.0f;
    switch (route) {
        case ROUTE_GEOMETRY: e = g; break;
        case ROUTE_PARALLAX: e = edge_par(d); break;
        case ROUTE_MATERIAL: e = edge_mat(d); break;
        default: return -1.0f;
    }
    return clamp01((g - e) * k);
}

static float s_deficit(Route route, float d, float v) {
    float ref = stagger_geo(d, v, SIN_A);
    if (ref < 0.0f) return -1.0f;
    if (route == ROUTE_GEOMETRY) return 0.0f;
    return ref;                  /* material / parallax: 无逐株相位 */
}

static float perceptibility(Route route, float d, float eye_height, float v) {
    if (route == ROUTE_GEOMETRY) return 0.0f;
    float e = e_deficit(route, d, eye_height);
    float s = s_deficit(route, d, v);
    if (e < 0.0f || s < 0.0f) return -1.0f;
    return e > s ? e : s;
}

/* 从最便宜的路开始，选第一条可察觉度不超过阈值的路 */
static Route choose_route(float d, float eye_height, float v) {
    Route r;
    for (r = ROUTE_MATERIAL; r < ROUTE_GEOMETRY; r++) {
        float p = perceptibility(r, d, eye_height, v);
        if (p >= 0.0f && p <= TAU) return r;
    }
    return ROUTE_GEOMETRY;
}

/* 跑速交叉点：材质/假几何的错落亏损达到阈值 TAU 的速度。
   S = omega*v*d*sin(a)/(c*pi/2)，解 S=TAU。 */
static float speed_crossover(float d, float sin_alpha) {
    if (d <= 0.0f || sin_alpha <= 0.0f) return -1.0f;
    return TAU * (COH_SPEED * M_PI * 0.5f) / (OMEGA * d * sin_alpha);
}

/* 两层边界密度突变幅度 */
static float density_jump(float d_high, float d_low) {
    if (d_high <= 0.0f || d_low < 0.0f) return -1.0f;
    return (d_high - d_low) / d_high;
}

/* 过渡宽度 = J*cov/GRAD_TAU。
   单位：(1)(1)/(1/m)=m。cov 按距离反比归一到 D_REF。
   边界露馅的信号是密度梯度 J/W，不是剪影或运动，
   所以用单独的梯度阈值 GRAD_TAU，而不是路线的 TAU。 */
static float transition_width(float jump, float distance) {
    if (jump < 0.0f || distance <= 0.0f) return -1.0f;
    float cov = D_REF / distance;
    return jump * cov / GRAD_TAU;
}

static float width_pixels(float width, float distance) {
    if (width < 0.0f || distance <= 0.0f) return -1.0f;
    return width / (distance * PIXEL_RAD);
}

static float mem_kb(Route route) {
    switch (route) {
        case ROUTE_GEOMETRY: return MEM_GEO_KB;
        case ROUTE_PARALLAX: return MEM_PAR_KB;
        case ROUTE_MATERIAL: return MEM_MAT_KB;
        default: return -1.0f;
    }
}

static float population(Route route) {
    switch (route) {
        case ROUTE_GEOMETRY: return D_NEAR;
        case ROUTE_PARALLAX: return D_FAKE;
        case ROUTE_MATERIAL: return D_MAT;
        default: return -1.0f;
    }
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    printf("# constants d_ref=%.3f d_far=%.3f theta=%.4f w=%.3f\n",
           D_REF, D_FAR, PIXEL_RAD, BLADE_W);

    /* ---- 四条判据：三条路并排 ---- */
    printf("# route E(d=2) S_slow S_fast mem_kb_m2 pop_m2 boundaries\n");
    {
        Route r;
        for (r = ROUTE_MATERIAL; r <= ROUTE_GEOMETRY; r++) {
            float e;
            switch (r) {
                case ROUTE_GEOMETRY: e = edge_geo(D_REF); break;
                case ROUTE_PARALLAX: e = edge_par(D_REF); break;
                default:            e = edge_mat(D_REF); break;
            }
            float ss = (r == ROUTE_GEOMETRY) ? stagger_geo(D_REF, V_SLOW, SIN_A) : 0.0f;
            float sf = (r == ROUTE_GEOMETRY) ? stagger_geo(D_REF, V_FAST, SIN_A) : 0.0f;
            int nb = (r == ROUTE_PARALLAX) ? 2 : (r == ROUTE_MATERIAL ? 1 : 0);
            printf("route=%-8s E=%.3f S_slow=%.3f S_fast=%.3f mem_kb_m2=%.2f pop_m2=%.0f boundaries=%d\n",
                   route_name(r), e, ss, sf, mem_kb(r), population(r), nb);
        }
    }

    /* ---- 第三条路的代价：两处密度突变与过渡宽度 ---- */
    float j_near = density_jump(D_NEAR, D_FAKE);
    float j_far  = density_jump(D_FAKE, D_MAT);
    float w_near = transition_width(j_near, D_REF);
    float w_far  = transition_width(j_far, D_FAR);
    float px_near = width_pixels(w_near, D_REF);
    float px_far  = width_pixels(w_far, D_FAR);
    printf("# hybrid boundaries: J=(D_high-D_low)/D_high, W=J*cov/GRAD_TAU (GRAD_TAU=%.1f 1/m)\n",
           GRAD_TAU);
    printf("boundary=near J=%.3f cov=%.3f W_m=%.4f W_px=%.2f\n",
           j_near, D_REF / D_REF, w_near, px_near);
    printf("boundary=far  J=%.3f cov=%.3f W_m=%.4f W_px=%.2f\n",
           j_far, D_REF / D_FAR, w_far, px_far);
    printf("width_ratio_far_over_near=%.3f = (J_far/J_near)*(cov_far/cov_near)=%.3f*%.3f "
           "half_near_m=%.4f\n",
           w_far / w_near, j_far / j_near, (D_REF / D_FAR) / (D_REF / D_REF),
           w_near * 0.5f);

    /* ---- 跑速交叉点 ---- */
    printf("# speed crossover at d=%.1f sin_a=%.3f -> v*=%.3f m/s\n",
           D_REF, SIN_A, speed_crossover(D_REF, SIN_A));

    /* ---- 选型相图：蹲下与否 x 快慢 ---- */
    printf("# case crouch v -> route (Edef,Sdef,P per cheapest passing route)\n");
    {
        float eyes[2] = { H_STAND, H_CROUCH };
        float vs[2] = { V_SLOW, V_FAST };
        int ci, vi;
        for (ci = 0; ci < 2; ci++) {
            for (vi = 0; vi < 2; vi++) {
                Route r = choose_route(D_REF, eyes[ci], vs[vi]);
                float ed = e_deficit(r, D_REF, eyes[ci]);
                float sd = s_deficit(r, D_REF, vs[vi]);
                printf("case crouch=%d v=%.1f -> %-8s Edef=%.3f Sdef=%.3f P=%.3f\n",
                       ci, vs[vi], route_name(r), ed, sd,
                       perceptibility(r, D_REF, eyes[ci], vs[vi]));
            }
        }
    }

    /* ---- 自检 ---- */
    check("edge_geo_sharp_at_2m", edge_geo(D_REF) == 1.0f);
    check("edge_geo_clamped", edge_geo(0.001f) <= 1.0f && edge_geo(0.001f) >= 0.0f);
    check("edge_mat_below_geo", edge_mat(D_REF) < edge_geo(D_REF));
    check("edge_mat_falls", edge_mat(20.0f) < edge_mat(D_REF));
    check("edge_par_between", edge_par(D_REF) > edge_mat(D_REF) && edge_par(D_REF) <= edge_geo(D_REF));
    check("edge_bad_distance", edge_geo(0.0f) < 0.0f);

    check("stagger_zero_at_rest", stagger_geo(D_REF, 0.0f, SIN_A) == 0.0f);
    check("stagger_grows_with_v",
          stagger_geo(D_REF, V_FAST, SIN_A) > stagger_geo(D_REF, V_SLOW, SIN_A));
    check("stagger_saturates", stagger_geo(D_REF, 100.0f, SIN_A) == 1.0f);
    check("stagger_head_on_zero", stagger_geo(D_REF, V_FAST, 0.0f) == 0.0f);

    check("crouch_more_sensitive", crouch_gain(H_CROUCH) > crouch_gain(H_STAND));
    check("stand_gain_one", fabsf(crouch_gain(H_STAND) - 1.0f) < 1e-5f);
    check("material_e_deficit_stand", fabsf(e_deficit(ROUTE_MATERIAL, D_REF, H_STAND) - 0.2308f) < 1e-3f);
    check("material_e_deficit_crouch", fabsf(e_deficit(ROUTE_MATERIAL, D_REF, H_CROUCH) - 0.5385f) < 1e-3f);
    check("geometry_zero_deficit",
          e_deficit(ROUTE_GEOMETRY, D_REF, H_CROUCH) == 0.0f &&
          s_deficit(ROUTE_GEOMETRY, D_REF, V_FAST) == 0.0f);
    check("parallax_better_edges_than_material",
          e_deficit(ROUTE_PARALLAX, D_REF, H_CROUCH) < e_deficit(ROUTE_MATERIAL, D_REF, H_CROUCH));
    check("parallax_same_stagger", s_deficit(ROUTE_PARALLAX, D_REF, V_FAST) ==
                                   s_deficit(ROUTE_MATERIAL, D_REF, V_FAST));

    check("jump_near", fabsf(j_near - 0.75f) < 1e-5f);
    check("jump_far", fabsf(j_far - 0.5f) < 1e-5f);
    check("jump_grows_with_drop", density_jump(2000.0f, 250.0f) > j_near);
    check("jump_bad_density", density_jump(0.0f, 0.0f) < 0.0f);
    check("width_near", fabsf(w_near - 0.075f) < 1e-5f);
    check("width_far", fabsf(w_far - 0.025f) < 1e-5f);
    check("far_not_wider_than_half", w_far <= w_near * 0.5f + 1e-6f);
    check("far_width_over_4px", px_far > 4.0f);
    check("width_bad_distance", transition_width(0.5f, 0.0f) < 0.0f);
    check("speed_crossover_value", fabsf(speed_crossover(D_REF, SIN_A) - 0.265f) < 1e-2f);
    check("below_crossover_slower", speed_crossover(D_REF, SIN_A) < V_FAST &&
                                    speed_crossover(D_REF, SIN_A) > V_SLOW);
    check("crossover_bad_alpha", speed_crossover(D_REF, 0.0f) < 0.0f);

    check("route_stand_slow_material", choose_route(D_REF, H_STAND, V_SLOW) == ROUTE_MATERIAL);
    check("route_stand_fast_geometry", choose_route(D_REF, H_STAND, V_FAST) == ROUTE_GEOMETRY);
    check("route_crouch_slow_parallax", choose_route(D_REF, H_CROUCH, V_SLOW) == ROUTE_PARALLAX);
    check("route_crouch_fast_geometry", choose_route(D_REF, H_CROUCH, V_FAST) == ROUTE_GEOMETRY);

    check("memory_order", mem_kb(ROUTE_MATERIAL) < mem_kb(ROUTE_PARALLAX) &&
                          mem_kb(ROUTE_PARALLAX) < mem_kb(ROUTE_GEOMETRY));
    check("population_order", population(ROUTE_MATERIAL) < population(ROUTE_PARALLAX) &&
                              population(ROUTE_PARALLAX) < population(ROUTE_GEOMETRY));

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
