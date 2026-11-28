#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
草地五项优化的收益/代价排序模型。
锚点来自仓库真实代码：
  - density.c: 400 blades/m^2, side=10 -> 40000, side=20 -> 160000
  - blade.c:   弯曲在 CPU 按草叶逐叶计算 (wind*h^3/(3*k))
  - density.c: LOD 按屏幕像素间距淡出 (min_pixels)
所有帧时代价以 ms 计，工程代价以人天计，分值 = 收益ms / 代价人天。
运行: python3 -I model.py
"""

import math

# ---------------------------------------------------------------- 基线参数
BLADES_PER_M2 = 400.0          # density.c 的测试密度
N0 = 2_000_000.0               # 参考场景草量: side=sqrt(2e6/400)=70.7m 的方形地块
SIDE0 = math.sqrt(N0 / BLADES_PER_M2)

DRAWS = 200.0                  # 基线绘制调用数 (按 tile/批次划分的草块)
T_DRAW = 0.0125                # 每调用 CPU+驱动固定开销 ms => 基线 2.5ms
VERT_PER_BLADE = 5             # 典型交叉贴片草叶顶点数
BYTES_OLD = 32.0               # 压缩前每顶点: pos3+normal+uv+切线 ≈ 32B
BYTES_NEW = 16.0               # 压缩后: half+oct normal+ packed uv ≈ 16B
BW = 500.0                      # 有效顶点获取带宽 GB/s

T_SH0 = 0.0015                  # 每草叶顶点处理(含弯曲输入) ms/千叶 => N0 下 3.0ms
T_BEND0 = 0.0010                # CPU 弯曲每千叶 ms => N0 下 2.0ms
T_SHADOW = 3.0                  # 动态阴影 pass 帧时 ms (重复一次几何+渲染目标)

FAR_FRAC_V = 0.40               # 远处草占总顶点比例
FAR_FRAC_D = 0.72               # 远处草块占绘制调用比例 (外圈 tile 数量多)
NH = N0                         # 顶点获取达到带宽饱和的草量 (N0 时压缩拿满收益)

# 工程代价 (人天)
COST = {
    "D_降远处草量": 2.0,
    "B_合并批次": 2.0,
    "V_弯曲入顶点着色器": 2.5,
    "S_阴影改贴图": 6.0,
    "C_压缩顶点格式": 2.5,
}

# ------------------------------------------------- 帧时基线 (N = N0)
def baseline_ms(n):
    draw = DRAWS * T_DRAW
    bytes_frame = n * VERT_PER_BLADE * BYTES_OLD                 # 字节
    fetch_ms = bytes_frame / 1e6 / BW
    sh = n / 1000.0 * T_SH0
    bend = n / 1000.0 * T_BEND0
    return {
        "draw": draw, "fetch": fetch_ms, "sh": sh,
        "bend": bend, "shadow": T_SHADOW,
        "total": draw + fetch_ms + sh + bend + T_SHADOW,
    }

base = baseline_ms(N0)

# ------------------------------------------------- 各项独立收益 (N = N0)
def benefit_D(n):
    """降远处草量: 砍掉远处草的顶点处理/获取 + 对应绘制调用。"""
    draw_save = DRAWS * FAR_FRAC_D * T_DRAW
    vert_save = (n / 1000.0 * T_SH0 +
                 n * VERT_PER_BLADE * BYTES_OLD / 1e6 / BW) * FAR_FRAC_V
    return draw_save + vert_save, draw_save, vert_save

def benefit_B():
    """合并批次: 200 调用 -> 4 调用, 只省固定开销。"""
    after = 4.0
    return (DRAWS - after) * T_DRAW

def benefit_V(n):
    """弯曲搬到顶点着色器: 省 CPU 弯曲; GPU 端顶点 ALU 增加 40% 抵消部分。"""
    bend = n / 1000.0 * T_BEND0
    extra = n / 1000.0 * T_SH0 * 0.4
    return bend - extra

def benefit_S():
    """动态阴影 -> 烘焙阴影贴图/高度图: 省整个阴影 pass, 留 0.7ms 采样管理。"""
    return T_SHADOW - 0.7

def benefit_C(n):
    """压缩顶点格式: 省带宽; 收益按饱和函数 n/(n+Nh) 折算。"""
    full = n * VERT_PER_BLADE * (BYTES_OLD - BYTES_NEW) / 1e6 / BW
    return full * n / (n + NH)

bD, d_draw, d_vert = benefit_D(N0)
bB = benefit_B()
bV = benefit_V(N0)
bS = benefit_S()
bC = benefit_C(N0)

BENEFIT = {
    "D_降远处草量": bD,
    "B_合并批次": bB,
    "V_弯曲入顶点着色器": bV,
    "S_阴影改贴图": bS,
    "C_压缩顶点格式": bC,
}
SCORE = {k: BENEFIT[k] / COST[k] for k in COST}

# ------------------------------------- 失效一: 依赖。先 B 后 D 的收益表达式
def benefit_D_after_B(n):
    """B 已摊薄固定开销后, D 的省调用部分按剩余调用折算。"""
    remaining_draws = 4.0
    draw_save = remaining_draws * FAR_FRAC_D * T_DRAW
    vert_save = (n / 1000.0 * T_SH0 +
                 n * VERT_PER_BLADE * BYTES_OLD / 1e6 / BW) * FAR_FRAC_V
    return draw_save + vert_save, draw_save, vert_save

bD2, d2_draw, d2_vert = benefit_D_after_B(N0)
score_D_after = bD2 / COST["D_降远处草量"]

# ------------------------------------- 失效二: 非线性。C 的分值随 N 变化
def score_C_at(n):
    return benefit_C(n) / COST["C_压缩顶点格式"]

# 临界草量 N*: C 的分值追平邻居 (其他项视为同场景固定分值)
def crossing_N(neighbor_key):
    target = SCORE[neighbor_key]
    full_rate = VERT_PER_BLADE * (BYTES_OLD - BYTES_NEW) / 1e6 / BW / COST["C_压缩顶点格式"]
    # score_C(n) = full_rate * n^2/(n+Nh) ; 解 n^2/(n+Nh) = target/full_rate
    k = target / full_rate
    disc = k * k + 4 * k * NH
    return (k + math.sqrt(disc)) / 2.0

n_star_S = crossing_N("S_阴影改贴图")

# 耦合视角: V 与 S 自身也随 N 变化, 必须校验 C 能否真正追上
def score_V_at(n):
    return benefit_V(n) / COST["V_弯曲入顶点着色器"]

def score_S_at(n):
    # 阴影 pass 含一次几何重渲染, 取 60% 固定 + 40% 随 N 线性 (N0 处归一)
    fixed = (T_SHADOW - 0.7) * 0.6
    var = (T_SHADOW - 0.7) * 0.4 * n / N0
    return (fixed + var) / COST["S_阴影改贴图"]

# C 渐近斜率 vs V 斜率: 比值若 <1 则 C 永远追不上 V
kC = VERT_PER_BLADE * (BYTES_OLD - BYTES_NEW) / 1e6 / BW / COST["C_压缩顶点格式"]
kV = (T_BEND0 / 1000.0 - T_SH0 / 1000.0 * 0.4) / COST["V_弯曲入顶点着色器"]
asym_ratio = kC / kV

def crossing_N_coupled_S():
    # score_C(n) = kC*n^2/(n+Nh); score_S(n) = a + b*n
    a = (T_SHADOW - 0.7) * 0.6 / COST["S_阴影改贴图"]
    b = (T_SHADOW - 0.7) * 0.4 / N0 / COST["S_阴影改贴图"]
    if kC <= b:
        return None  # C 渐近斜率不大于 S 的线性斜率 -> 无有限交叉
    lo, hi = N0, 50e6
    for _ in range(200):
        mid = (lo + hi) / 2
        if kC * mid * mid / (mid + NH) < a + b * mid:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

n_star_coupled = crossing_N_coupled_S()

# 失效一的适用条件: D-after 反超 B 所需的草量 (顶点项随 N 线性, 调用项已塌缩)
vert_rate = (T_SH0 / 1000.0 + VERT_PER_BLADE * BYTES_OLD / 1e6 / BW) * FAR_FRAC_V
n_swap_back = (bB - 4.0 * FAR_FRAC_D * T_DRAW) / vert_rate

# ----------------------------------------------- 敏感性: B 代价估错 ±30%
delta = 0.30
score_B_hi30 = bB / (COST["B_合并批次"] * (1 + delta))   # 代价高估 30%
score_B_lo30 = bB / (COST["B_合并批次"] * (1 - delta))   # 代价低估 30%

# B 从 #2 掉到 #3 (低于 V) 的翻转阈值: bB/(cB*(1+δ)) = SCORE_V
flip_down = bB / (SCORE["V_弯曲入顶点着色器"] * COST["B_合并批次"]) - 1
# B 升到 #1 (超过 D) 的翻转阈值: bB/(cB*(1+δ)) = SCORE_D  (δ<0 表示实际更便宜)
flip_up = bB / (SCORE["D_降远处草量"] * COST["B_合并批次"]) - 1
# 依赖场景下 D/B 互换对 B 代价误差的容忍: score_D_after = score_B(1+δ)
flip_dep = bB / (score_D_after * COST["B_合并批次"]) - 1

# 分值 20% 误差下的排序稳健性: 相邻分值间距
order = sorted(SCORE, key=lambda k: -SCORE[k])
gaps = {f"{order[i]} > {order[i+1]}":
        SCORE[order[i]] / SCORE[order[i+1]] - 1 for i in range(len(order)-1)}

# ----------------------------------------------------------------- 输出
def line(t=""): print(t)

line("==== 基线 (N0=%.2e 草, 地块边长 %.1fm, 400 草/m2) ====" % (N0, SIDE0))
for k, v in base.items():
    line("  %-7s %6.2f ms" % (k, v))
line()
line("==== 独立收益 / 代价 / 分值 (N0) ====")
line("  %-18s %8s %8s %8s" % ("项目", "收益ms", "代价人天", "分值"))
for k in order:
    line("  %-18s %8.2f %8.1f %8.2f" % (k, BENEFIT[k], COST[k], SCORE[k]))
line()
line("排序: " + " > ".join(order))
line()
line("==== 失效一 (依赖): 先 B 后 D ====")
line("  D 独立: 省调用 %.2f + 省顶点 %.2f = %.2f ms, 分值 %.2f"
     % (d_draw, d_vert, bD, SCORE["D_降远处草量"]))
line("  B 先做后 D: 省调用 %.2f + 省顶点 %.2f = %.2f ms, 分值 %.2f"
     % (d2_draw, d2_vert, bD2, score_D_after))
line("  B 分值 %.2f  ->  互换前 D(%.2f)>B(%.2f), 互换后 B(%.2f)>D(%.2f)"
     % (SCORE["B_合并批次"], SCORE["D_降远处草量"], SCORE["B_合并批次"],
        SCORE["B_合并批次"], score_D_after))
line("  互换成立的代价误差容忍阈值 δ_dep = %.1f%% (δ 为 B 实际代价相对估值的偏差)"
     % (flip_dep * 100))
line()
line("==== 失效二 (非线性): C 的分值随草量 ====")
for n in (0.5e6, N0, 5e6, 10e6):
    line("  N=%6.1fM  score_C = %.3f   score_V = %.3f  score_S = %.3f"
         % (n / 1e6, score_C_at(n), score_V_at(n), score_S_at(n)))
line("  N* (C 追平 S, 把 S/V 视为固定的上界) = %.2f 草 (边长 %.1fm, %.2fx N0)"
     % (n_star_S, math.sqrt(n_star_S / BLADES_PER_M2), n_star_S / N0))
if n_star_coupled is None:
    bS_slope = (T_SHADOW - 0.7) * 0.4 / N0 / COST["S_阴影改贴图"]
    line("  N* (全耦合, S 的阴影几何也随 N): 无有限交叉 (kC=%.2e <= bS=%.2e)"
         % (kC, bS_slope))
    line("    原因: 每草叶阴影几何重传 ~45B 大于 C 每草叶省的 16B, S 的边际斜率更高")
else:
    line("  N* (全耦合) = %.2f 草" % n_star_coupled)
line("  C 对 V: 渐近斜率比 kC/kV = %.2f < 1 -> V 自身随 N 线性增长, C 永远追不上 V"
     % asym_ratio)
line()
line("==== 两个失效的适用条件 ====")
line("  失效一: B 先做后 D 反超 B 的临界草量 N_dep = %.2fM (边长 %.1fm)"
     % (n_swap_back / 1e6, math.sqrt(n_swap_back / BLADES_PER_M2)))
line("    -> N < N_dep 时 B>D 互换成立; N >= N_dep 时即使先合并批次, 降草量仍排前")
line("  失效二: 冻结其他项分值时临界草量 N* = %.1fM~%.1fM (边长 %.0f~%.0fm);"
     % (SCORE["S_阴影改贴图"] / kC / 1e6, n_star_S / 1e6,
        math.sqrt(SCORE["S_阴影改贴图"] / kC / BLADES_PER_M2),
        math.sqrt(n_star_S / BLADES_PER_M2)))
line("         全耦合下 C 无有限交叉 -> 低/中草量 C 固定垫底, 超大场景才需重估")
line()
line("==== 敏感性: B 代价 ±30% ====")
line("  B 分值: 基准 %.2f | 高估30%% %.2f | 低估30%% %.2f"
     % (SCORE["B_合并批次"], score_B_hi30, score_B_lo30))
line("  前两名 D=%.2f, B 区间 [%.2f, %.2f], V=%.3f"
     % (SCORE["D_降远处草量"], score_B_hi30, score_B_lo30, SCORE["V_弯曲入顶点着色器"]))
line("  B 降到 #3 的阈值 δ_down = +%.1f%%; B 升到 #1 的阈值 δ_up = %.1f%%"
     % (flip_down * 100, flip_up * 100))
line("  分值翻倍阈值 = 实际代价只有估值的 50% (δ=-50%); 减半阈值 = 超支 100% (δ=+100%)")
line("  依赖场景 D/B 互换对 B 代价误差的容忍: δ_dep = +%.1f%%" % (flip_dep * 100))
line()
line("==== 相邻分值间距 (20% 误差稳健性) 与保守排序 ====")
for g, v in gaps.items():
    line("  %-40s 间距 %.1f%% %s" % (g, v * 100, "稳健" if v > 0.2 else "脆弱"))
line()
line("  点估计分值带 ±20%:")
for k in order:
    s = SCORE[k]
    line("    %-18s %.2f  [%.2f, %.2f]" % (k, s, s * 0.8, s * 1.2))
line()
line("  保守排序 (每项取分值下界 /1.2, 重叠者视为并列):")
cons = sorted(((k, SCORE[k] / 1.2) for k in order), key=lambda t: -t[1])
line("    " + " > ".join("%s(%.2f)" % (k, s) for k, s in cons))
line("    S 与 V 下界区间重叠 -> 同档, 实施时按阴影是否为真实瓶颈二选一")
