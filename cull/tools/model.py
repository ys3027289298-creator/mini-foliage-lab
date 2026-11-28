"""Grass culling model: retention fractions, granularity cost, optimum.

Run with: python3 -I cull/tools/model.py
All numbers are cross-checked against direct Monte Carlo / brute force so the
analytic claims stay within the 20% error budget.
"""
import math
import random


# ---------------------------------------------------------------- part 1: retention

def p_iso(theta):
    """Isotropic normal distribution over the hemisphere: p(theta)=1/2 sin theta."""
    return 0.5 * math.sin(theta)


def retain_single_sided(pdf):
    """Single-sided blade: kept when n.v > 0, i.e. theta in [0, pi/2)."""
    return sum(pdf(i * math.pi / 100000.0) * math.pi / 100000.0
               for i in range(50000))


def retain_double_sided(tau):
    """Double-sided blade with |n.v| >= tau grazing cutoff.

    Isotropic: P(|cos theta| < tau) = tau, so R2(tau) = 1 - tau.
    tau = 0 reproduces the pure back-face test, which culls nothing.
    """
    return 1.0 - max(0.0, min(1.0, tau))


def monte_carlo_retain(tau, double_sided, trials=2_000_000):
    rng = random.Random(42)
    kept = 0
    for _ in range(trials):
        # isotropic direction: u = cos theta uniform on [-1, 1]
        u = rng.uniform(-1.0, 1.0)
        d = abs(u) if double_sided else u
        if d >= tau:
            kept += 1
    return kept / trials


# ---------------------------------------------------------------- part 2: granularity cost

def survivors(M, s, g):
    """Blades drawn after culling in tufts of g (tuft kept unless all g cull)."""
    return M * (1.0 - (1.0 - s) ** g)


def cull_cost(M, g, c):
    """Time spent on cull tests alone: one test per tuft."""
    return c * M / g


def total_cost(M, s, g, c, d):
    """Cull time plus draw time for the survivors."""
    return cull_cost(M, g, c) + d * survivors(M, s, g)


def optimal_granularity(s, alpha):
    """g* maximising net benefit. alpha = c/d, s = per-blade survival chance.

    Benefit per candidate blade: B(g) = (1-s)^g - alpha/g (draw saved minus
    test cost). B'(g)=0 gives alpha/g^2 = -ln(1-s)*(1-s)^g, hence
        g* = -(2/L) W_0(-(L/2) sqrt(alpha/L)), L = -ln(1-s).
    The W_0 branch is the local MAXIMUM (W_{-1} is a minimum at large g).
    Global answer = best of {boundary g=1, interior W_0 point}; if neither
    beats the no-cull baseline (B <= 0) culling never pays back -> inf.
    """
    if not 0.0 < s < 1.0:
        raise ValueError("s must lie in (0, 1)")
    L = -math.log(1.0 - s)
    arg = -(L / 2.0) * math.sqrt(alpha / L)

    def benefit(g):
        return (1.0 - s) ** g - alpha / g

    best_g, best_b = 1.0, benefit(1.0)
    if arg >= -1.0 / math.e:  # stationary point exists on the W_0 branch
        w = lambert_w(arg, branch=0)
        g_int = -(2.0 / L) * w
        if g_int >= 1.0 and benefit(g_int) > best_b:
            best_g, best_b = g_int, benefit(g_int)
    return best_g if best_b > 0.0 else math.inf


def lambert_w(x, branch):
    """Newton solve w e^w = x. branch -1 starts below -1, branch 0 near 0."""
    w = -2.0 if branch == -1 else x / (1.0 + x)
    for _ in range(200):
        ew = math.exp(w)
        step = (w * ew - x) / (ew * (w + 1.0))
        w -= step
        if abs(step) < 1e-14:
            break
    return w


def brute_optimum(M, s, c, d, gmax=4096):
    """Continuous fine-grid search; inf means no granularity beats baseline."""
    baseline = d * M
    best_g, best_c = 1.0, total_cost(M, s, 1, c, d)
    n = 400000
    for i in range(1, n + 1):
        g = 1.0 + (gmax - 1.0) * i / n
        tc = total_cost(M, s, g, c, d)
        if tc < best_c:
            best_c, best_g = tc, g
    return best_g if best_c < baseline else math.inf


# ---------------------------------------------------------------- checks

def main():
    print("== part 1: retention, isotropic normals ==")
    r1 = retain_single_sided(p_iso)
    print(f"single-sided integral R1        = {r1:.4f} (theory 0.5)")
    mc1 = monte_carlo_retain(0.0, double_sided=False)
    print(f"single-sided Monte Carlo        = {mc1:.4f}, rel err {abs(mc1-0.5)/0.5:.3%}")
    for tau in (0.0, 0.1, 0.2):
        r2 = retain_double_sided(tau)
        mc2 = monte_carlo_retain(tau, double_sided=True)
        print(f"double-sided tau={tau:3.1f}: formula {r2:.4f}, MC {mc2:.4f}, "
              f"rel err {abs(mc2-r2)/r2:.3%}")

    print("\n== part 2: fine vs coarse overhead (lab patch) ==")
    N, fov_frac = 40000, 1.0 / 3.0      # 10 m patch, 400 blades/m2, 1/3 in frustum
    M = N * fov_frac
    c, d = 4e-9, 100e-9                 # 4 ns per test, 100 ns per blade drawn
    print(f"M={M:.0f} candidates, c={c*1e9:.0f} ns, d={d*1e9:.0f} ns, alpha={c/d:.3f}")
    for s, tag in ((1.0 / 3.0, "frustum stage, s=1/3"),
                   (0.9, "back-face stage, double-sided tau=0.1, s=0.9")):
        print(f"-- {tag}")
        for g in (1, 8):
            cc = cull_cost(M, g, c) * 1e6
            sv = survivors(M, s, g)
            tc = total_cost(M, s, g, c, d) * 1e6
            print(f"  g={g:2d}: cull {cc:8.2f} us, survivors {sv:8.0f} "
                  f"({sv/M:6.2%}), total {tc:8.2f} us")
        print(f"  no cull baseline: {d*M*1e6:.2f} us")

    print("\n== optimum: closed form vs brute force ==")
    worst = 0.0
    for s in (0.1, 0.33, 0.5, 0.9):
        for alpha in (0.02, 0.05, 0.1, 0.3, 0.5, 0.8):
            g_star = optimal_granularity(s, alpha)
            g_brute = brute_optimum(M, s, alpha * d, d)
            if math.isinf(g_star) and math.isinf(g_brute):
                tag, err = "no payback (both)", 0.0
            elif math.isinf(g_star) or math.isinf(g_brute):
                tag, err = f"mismatch {g_star} vs {g_brute}", 1.0
            elif g_star <= 1.0001:
                tag, err = f"boundary g=1 (brute {g_brute:.2f})", abs(g_brute - 1.0)
            else:
                err = abs(g_star - g_brute) / g_brute
                tag = f"g*={g_star:6.2f} brute={g_brute:6.2f}"
            worst = max(worst, err)
            print(f"  s={s:4.2f} alpha={alpha:4.2f}: {tag:30s} rel err {err:.2%}")
    print(f"worst closed-form vs brute error: {worst:.2%} (budget 20%)")

    print("\n== worked interior optimum ==")
    s, alpha = 1.0 / 3.0, 0.5
    g = optimal_granularity(s, alpha)
    print(f"s=1/3, alpha=0.5 -> g* = {g:.2f} blades/tuft")
    L = -math.log(1 - s)
    print(f"stationary check: alpha/g^2 = {alpha/g**2:.5f}, "
          f"L(1-s)^g = {L*(1-s)**g:.5f}")


if __name__ == "__main__":
    main()
