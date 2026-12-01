"""Cross-validation for the lod distance-transition / thinning model.

Run with:  python3 -I lod/tools/model.py

It does three things:
  1. re-derives the bandwidth and the block-variance model from the formulas
     and checks them against an independent Monte Carlo (stdlib only);
  2. re-implements the exact deterministic fingerprint of lod/src/lod.c
     (splitmix64 keys, hash positions, integer quota, FNV-1a) and compares it
     with two `./lod --fingerprint` process runs -- same seed must give the
     same set in two languages and two processes;
  3. runs the C self-test, parses its METRIC/VARCURVE lines and checks the
     reported numbers against the analytic model inside the 20% budget.

Exit code 0 iff every cross-check passes.
"""
import math
import re
import subprocess
import sys
from pathlib import Path

# ---------------------------------------------------------------- constants
N_HI, N_LO = 10000, 5000
P_LO = N_LO / N_HI          # 0.5
CMAX = 1.0 - P_LO            # 0.5
FIELD_L = 100.0
V_CAM, FPS = 6.0, 60.0
RATE_Q = 50.0                # blades/frame accepted change budget
W_DESIGN = 10.0
FRAME_STEP = V_CAM / FPS     # 0.1 m
T_FRAMES = int(round(W_DESIGN / FRAME_STEP))   # 100
U_BOUND = 25.0
M_DESIGN = 10
B_DESIGN = M_DESIGN * M_DESIGN
M_CMP = 11
B_CMP = M_CMP * M_CMP
SEED0 = 20261202
R_SEEDS = 32
TOL = 0.20                   # the task's 20% error budget

GOLD1 = 0x9E3779B97F4A7C15
GOLD2 = 0xBF58476D1CE4E5B9
GOLD3 = 0x94D049BB133111EB
KPOS = 0x85EBCA77C2B2AE63
MASK64 = (1 << 64) - 1
INV_2P53 = 1.0 / (1 << 53)
FNV_OFFSET = 0xCBF29CE484222325
FNV_PRIME = 0x100000001B3

failures = 0


def check(name, ok, detail=""):
    print(f"py:{name}={'1' if ok else '0'} {detail}")
    if not ok:
        global failures
        failures += 1


def rel_err(a, b):
    return abs(a - b) / abs(b) if b != 0 else float("inf")


# ------------------------------------------------- exact hash/fingerprint spec
def splitmix64(x):
    x = (x + GOLD1) & MASK64
    x = ((x ^ (x >> 30)) * GOLD2) & MASK64
    x = ((x ^ (x >> 27)) * GOLD3) & MASK64
    return x ^ (x >> 31)


def key01(seed, i):
    """Must match key01() in lod/src/lod.c exactly."""
    inner = splitmix64((i + 1) & MASK64)
    h = splitmix64(seed ^ inner)
    return (h >> 11) * INV_2P53


def pos01(seed, i, axis):
    """Must match pos01() in lod/src/lod.c exactly."""
    x = (seed + axis * GOLD1 + i * KPOS) & MASK64
    h = splitmix64(x)
    return (h >> 11) * INV_2P53


def fnv1a_kept(keep):
    h = FNV_OFFSET
    for i, kept in enumerate(keep):
        if not kept:
            continue
        for byte in (i & 0xFF, (i >> 8) & 0xFF, (i >> 16) & 0xFF, (i >> 24) & 0xFF):
            h ^= byte
            h = (h * FNV_PRIME) & MASK64
    return h


def build_population(seed, m):
    """Return keys, block ids for the canonical scenario (C-identical)."""
    keys = [key01(seed, i) for i in range(N_HI)]
    bids = []
    for i in range(N_HI):
        x = pos01(seed, i, 0) * FIELD_L
        y = pos01(seed, i, 1) * FIELD_L
        bx = min(m - 1, int(x / FIELD_L * m))
        by = min(m - 1, int(y / FIELD_L * m))
        bids.append(bx + by * m)
    return keys, bids


def fixed_kept(keys, k):
    c = k / (2.0 * T_FRAMES)
    return [u >= c for u in keys]


def strat_kept_flags(keys, bids, m, k):
    """Integer monotone quota + stable per-block key rank; matches the C."""
    B = m * m
    blocks = [[] for _ in range(B)]
    for i, (u, b) in enumerate(zip(keys, bids)):
        blocks[b].append((u, i))
    keep = [False] * N_HI
    counts = [0] * B
    for b, items in enumerate(blocks):
        items.sort(key=lambda t: (t[0], t[1]))
        n = len(items)
        rem = (n * k + T_FRAMES) // (2 * T_FRAMES)   # C integer rule
        counts[b] = n - rem
        for u, idx in items[rem:]:
            keep[idx] = True
    return keep, counts


def canonical_fingerprints(seed=SEED0, m=M_DESIGN):
    keys, bids = build_population(seed, m)
    fkeep = fixed_kept(keys, T_FRAMES)
    fp_f = fnv1a_kept(fkeep)
    skeep, scounts = strat_kept_flags(keys, bids, m, T_FRAMES)
    fp_s = fnv1a_kept(skeep)
    return (sum(fkeep), fp_f, sum(skeep), fp_s)


# ------------------------------------------------------------------ analytics
def bandwidth_formula():
    """W = dN / q * (v/fps); q is the accepted per-frame count change."""
    frames = (N_HI - N_LO) / RATE_Q
    return frames, frames * FRAME_STEP


def var_fixed_pred(B, p=P_LO):
    return N_HI * p / B * (1.0 - p / B)


def var_strat_pred(B, p=P_LO):
    return p * p * N_HI / B * (1.0 - 1.0 / B) + 1.0 / 16.0


def min_blocks(U, stratified):
    pred = var_strat_pred if stratified else var_fixed_pred
    for B in range(2, 20000):
        if pred(B) <= U:
            return B
    return -1


def block_variance(counts):
    B = len(counts)
    mu = sum(counts) / B
    return sum((c - mu) ** 2 for c in counts) / (B - 1)


def mc_variance_curve(grids, seeds=R_SEEDS):
    out = {}
    for m in grids:
        B = m * m
        vf = []
        vs = []
        for s in range(seeds):
            seed = SEED0 + s * 7919
            keys, bids = build_population(seed, m)
            fk = [0] * B
            for u, b in zip(keys, bids):
                if u >= 0.5:
                    fk[b] += 1
            _, sk = strat_kept_flags(keys, bids, m, T_FRAMES)
            vf.append(block_variance(fk))
            vs.append(block_variance(sk))
        out[B] = (sum(vf) / len(vf), sum(vs) / len(vs))
    return out


def mc_bandwidth(seeds=R_SEEDS):
    ws, drops = [], []
    for s in range(seeds):
        seed = SEED0 + s * 7919
        keys, _ = build_population(seed, M_DESIGN)
        ts = sorted(2.0 * u for u in keys if u < CMAX)
        i10 = int(0.1 * (len(ts) - 1))
        i90 = int(0.9 * (len(ts) - 1))
        ws.append((ts[i90] - ts[i10]) / 0.8 * W_DESIGN)
        kend = sum(1 for u in keys if u >= 0.5)
        drops.append((N_HI - kend) / T_FRAMES)
    return sum(ws) / len(ws), sum(drops) / len(drops)


# ----------------------------------------------------------------- C interop
def find_binary():
    p = Path(__file__).resolve().parents[1] / "lod"
    return p if p.exists() else None


def parse_c_output(text):
    checks = {}
    metrics = {}
    curves = []
    for line in text.splitlines():
        stripped = line.strip()
        m = re.fullmatch(r"([A-Za-z0-9_]+)=([01])", stripped)
        if m:
            checks[m.group(1)] = int(m.group(2))
        # METRIC lines: tokenise every key=value pair (values are whitespace-free)
        if stripped.startswith("METRIC"):
            body = stripped[len("METRIC"):].strip()
            for key, val in re.findall(r"([A-Za-z_][A-Za-z0-9_]*)=(\S+)", body):
                metrics.setdefault(key, []).append(val)
        cm = re.search(r"VARCURVE m=\s*(\d+) B=\s*(\d+).*?"
                       r"VF_pred=\s*([\d.]+) VF_mc=\s*([\d.]+).*?"
                       r"VS_pred=\s*([\d.]+) VS_mc=\s*([\d.]+)", line)
        if cm:
            m_, B, vfp, vfm, vsp, vsm = cm.groups()
            curves.append(dict(m=int(m_), B=int(B),
                               vf_pred=float(vfp), vf_mc=float(vfm),
                               vs_pred=float(vsp), vs_mc=float(vsm)))
    # collapse single-valued metrics
    flat = {k: (v[0] if len(v) == 1 else v) for k, v in metrics.items()}
    return checks, flat, curves


def run_c_crosscheck():
    binp = find_binary()
    if binp is None:
        print("py:c_binary=absent (run `make -C lod crosscheck` after build)")
        return None
    print(f"== C cross-validation via {binp} ==")
    fp1 = subprocess.run([str(binp), "--fingerprint"], capture_output=True,
                         text=True, timeout=120)
    fp2 = subprocess.run([str(binp), "--fingerprint"], capture_output=True,
                         text=True, timeout=120)
    check("c_fingerprint_two_processes_identical", fp1.stdout == fp2.stdout,
          fp1.stdout.strip())
    mfp = re.search(r"fixed_count=(\d+) fixed_fp=0x([0-9a-f]+) "
                   r"strat_count=(\d+) strat_fp=0x([0-9a-f]+)", fp1.stdout)
    c_fp = None
    if mfp:
        c_fp = (int(mfp.group(1)), int(mfp.group(2), 16),
                int(mfp.group(3)), int(mfp.group(4), 16))
        py_fp = canonical_fingerprints()
        print(f"  C  fp: fixed={c_fp[0]} 0x{c_fp[1]:016x} strat={c_fp[2]} "
              f"0x{c_fp[3]:016x}")
        print(f"  Py fp: fixed={py_fp[0]} 0x{py_fp[1]:016x} strat={py_fp[2]} "
              f"0x{py_fp[3]:016x}")
        check("fingerprint_matches_c_bitwise", c_fp == py_fp)
    else:
        check("c_fingerprint_parse", False, fp1.stdout[:200])

    run = subprocess.run([str(binp)], capture_output=True, text=True, timeout=300)
    if run.returncode != 0:
        print("  C self-test exited", run.returncode)
        print(run.stdout[-2000:])
    checks, metrics, curves = parse_c_output(run.stdout)
    bad = [n for n, ok in checks.items() if ok != 1 and n != "all_ok"]
    check("c_all_check_lines_pass",
          not bad and checks.get("all_ok") == 1 and len(checks) >= 40,
          f"parsed={len(checks)} bad={bad} all_ok={checks.get('all_ok')}")

    def mnum(key):
        v = metrics.get(key)
        if isinstance(v, list):
            v = v[0]
        return float(v)

    # bandwidth: C formula and MC agree with the independent derivation
    W_frames, W_formula = bandwidth_formula()
    check("c_bandwidth_formula_10m",
          near_rel_safe(mnum("bandwidth_W_m"), W_formula, 1e-6),
          f"C={mnum('bandwidth_W_m'):.3f} Py={W_formula:.3f}")
    check("c_bandwidth_mc_within_20pct",
          rel_err(mnum("bandwidth_W_mc_m"), W_formula) <= TOL,
          f"C_mc={mnum('bandwidth_W_mc_m'):.3f}")
    check("c_rate_50", near_rel_safe(mnum("rate_per_frame"), RATE_Q, 1e-6))
    check("c_blocks_fixed_200", int(mnum("blocks_required_fixed")) == 200,
          f"got {mnum('blocks_required_fixed'):.0f}")
    check("c_blocks_strat_100", int(mnum("blocks_required_strat")) == 100,
          f"got {mnum('blocks_required_strat'):.0f}")
    check("c_rank_winner_stratified",
          metrics.get("rank_static_winner") == "stratified",
          str(metrics.get("rank_static_winner")))
    check("c_score_strat_lower",
          mnum("rank_score_strat") < mnum("rank_score_fixed"),
          f"F={mnum('rank_score_fixed'):.4f} S={mnum('rank_score_strat'):.4f}")

    # every C VARCURVE point agrees with the analytic model within 20%
    curve_ok = True
    for c in curves:
        if rel_err(c["vf_mc"], c["vf_pred"]) > TOL or \
           rel_err(c["vs_mc"], c["vs_pred"]) > TOL:
            curve_ok = False
            print(f"  curve mismatch B={c['B']}: "
                  f"VF {c['vf_mc']:.2f}/{c['vf_pred']:.2f} "
                  f"VS {c['vs_mc']:.2f}/{c['vs_pred']:.2f}")
    check("c_var_curve_all_within_20pct", curve_ok, f"{len(curves)} grid points")
    return checks


def near_rel_safe(a, b, rel):
    return rel_err(a, b) <= rel


# --------------------------------------------------------------------- main
def main():
    print("== 1. transition bandwidth ==")
    frames, W = bandwidth_formula()
    print(f"  dN={N_HI - N_LO}, q={RATE_Q:.0f}/frame, v={V_CAM} m/s, "
          f"fps={FPS:.0f} -> {frames:.0f} frames x {FRAME_STEP:.2f} m "
          f"= W={W:.2f} m")
    check("bw_formula_is_10m", abs(W - W_DESIGN) < 1e-9)
    W_mc, drop_mc = mc_bandwidth()
    print(f"  independent MC 10-90 extrapolated W={W_mc:.3f} m "
          f"(err {rel_err(W_mc, W):.2%}); mean drop={drop_mc:.2f}/frame "
          f"(budget {RATE_Q:.0f})")
    check("py_bw_mc_within_20pct", rel_err(W_mc, W) <= TOL)
    check("py_mean_drop_within_20pct", rel_err(drop_mc, RATE_Q) <= TOL)

    print("\n== 2. unevenness variance model and block count ==")
    print(f"  U={U_BOUND:.0f} blades^2 -> fixed B_req={min_blocks(U_BOUND, False)} "
          f"(V={var_fixed_pred(200):.2f}); "
          f"strat B_req={min_blocks(U_BOUND, True)} (V={var_strat_pred(100):.2f})")
    check("py_blocks_fixed_200", min_blocks(U_BOUND, False) == 200)
    check("py_blocks_strat_100", min_blocks(U_BOUND, True) == 100)
    mc = mc_variance_curve([10, 11, 12, 15])
    for B, (vf, vs) in sorted(mc.items()):
        fp, sp = var_fixed_pred(B), var_strat_pred(B)
        print(f"  B={B:4d}: VF mc={vf:7.2f} pred={fp:7.2f} err={rel_err(vf, fp):.1%} | "
              f"VS mc={vs:7.2f} pred={sp:7.2f} err={rel_err(vs, sp):.1%}")
        check(f"py_var_fixed_B{B}_within_20pct", rel_err(vf, fp) <= TOL)
        check(f"py_var_strat_B{B}_within_20pct", rel_err(vs, sp) <= TOL)
    check("py_strat_B121_meets_U", mc[B_CMP][1] <= U_BOUND)
    check("py_fixed_B121_over_U", mc[B_CMP][0] > U_BOUND)

    print("\n== 3. determinism (same seed -> same set) ==")
    fp1 = canonical_fingerprints()
    fp2 = canonical_fingerprints()
    check("py_same_seed_same_fingerprint", fp1 == fp2,
          f"fixed 0x{fp1[1]:016x} / strat 0x{fp1[3]:016x}")
    fp_other = canonical_fingerprints(SEED0 + 1)
    check("py_different_seed_differs", fp_other != fp1)

    print("\n== 4. per-frame re-random flicker vs fixed keys ==")
    # fast xorshift stream mimicking a fresh random key every frame
    state = 0xF1C3E123
    def xr():
        nonlocal state
        x = state
        x ^= (x << 13) & MASK64
        x ^= x >> 7
        x ^= (x << 17) & MASK64
        state = x & MASK64
        return (state >> 11) * INV_2P53
    prev = [xr() < 0.5 for _ in range(N_HI)]
    toggles = 0
    FR = 200
    for _ in range(FR):
        cur = [xr() < 0.5 for _ in range(N_HI)]
        toggles += sum(a != b for a, b in zip(cur, prev))
        prev = cur
    rate = toggles / (FR * N_HI)
    print(f"  naive fresh-key toggle rate = {rate:.4f} per instance/frame "
          f"(Bernoulli p=0.5 -> 2p(1-p)=0.5); fixed keys at fixed distance = 0")
    check("py_naive_flicker_rate_near_half", abs(rate - 0.5) < 0.02 and rate > 0.3)

    print("\n== 5. C module cross-check ==")
    run_c_crosscheck()

    print(f"\nmodel_all_ok={'1' if failures == 0 else '0'} "
          f"(failures={failures})")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
