# Floating-point checks for boundary_structure.md. Evidence, not proofs.
#   1. W(c,s) = (1 - per(c^2,s^2)/4)/4 against (1/4) * integral of K over the window triangle.
#   2. Random regular pairs built from rule (E): X = 2, Lemma J, Theta constant, Theta = (1 + sum nu)/4.
#   3. Lemma 5: the two rectangle constructions, with random parameters.
# Usage: python boundary_checks.py        (needs scipy)
import math
import random
from scipy import integrate

D = 180.0


# ---------- the target ----------
def setting(rho):
    c = 1 / math.sqrt(1 + rho * rho)
    s = rho * c

    def P(t):
        return math.sqrt(c * c * math.cos(t) ** 2 + s * s * math.sin(t) ** 2)

    def Q(t):
        return math.sqrt(s * s * math.cos(t) ** 2 + c * c * math.sin(t) ** 2)

    def Ft(t, sg):                      # F(a(t), b(sg)), radians
        ax, ay = c * math.cos(t) / P(t), s * math.sin(t) / P(t)
        bx = P(sg) * math.cos(sg) - Q(sg) * math.sin(sg)
        by = P(sg) * math.sin(sg) + Q(sg) * math.cos(sg)
        return c * ax * bx + s * ay * by

    return c, s, Ft


def quarter_perimeter(x, y):
    v, _ = integrate.quad(lambda b: math.sqrt(x * x * math.sin(b) ** 2 + y * y * math.cos(b) ** 2),
                          0, math.pi / 2, epsabs=1e-13, limit=400)
    return v


def window_integral(rho, t):
    # (1/4) * int int_{t <= tau < sigma <= t+90} K = (1/4) * int [dF/dtau(tau, t+90) - dF/dtau(tau, tau)] dtau,
    # with the tau-derivative taken by central differences of F itself.
    c, s, Ft = setting(rho)
    e = 1e-5
    dF = lambda tau, sg: (Ft(tau + e, sg) - Ft(tau - e, sg)) / (2 * e)
    top = t + math.pi / 2
    brk = [x for x in (math.pi / 2, math.pi, 3 * math.pi / 2) if t < x < top]
    v, _ = integrate.quad(lambda tau: dF(tau, top) - dF(tau, tau), t, top, points=brk or None,
                          epsabs=1e-11, epsrel=1e-10, limit=800)
    return v / 4


# ---------- odd sign functions given by their jumps ----------
def odd_value(x, jumps, before):
    # jumps: increasing, within a span < 180; value `before` just below jumps[0]; odd under x -> x + 180
    m = math.floor((x - jumps[0]) / D)
    y = x - D * m
    k = sum(1 for j in jumps if j <= y)
    return before * (-1) ** (k + m)


def pairs_in_Bprime(fj, gj):
    # fj, gj: lists of (position, sign of the jump), one half-turn each; returns (tau, sigma, sign) with tau < sigma < tau + 90
    out = []
    for tau, df in fj:
        for sg, dg in gj:
            m = math.floor((tau + 90.0 - sg) / D)
            sp = sg + D * m
            if sp > tau:
                out.append((tau, sp, df * dg * (-1) ** m))
    return out


def theta(pairs, t):
    return sum(sgn for tau, sp, sgn in pairs if ((tau - t) % D) + (sp - tau) <= 90.0)


# ---------- 2. random pairs built from (E) ----------
def random_pair(rng):
    ng = rng.choice((1, 3, 3, 3, 5))
    sg = sorted(rng.uniform(0, D) for _ in range(ng))
    g = lambda x: odd_value(x, sg, 1)
    brk = sorted([u for u in sg] + [(u + 90.0) % D for u in sg])
    n = len(brk)
    ends = brk + [brk[0] + D]
    mids = [0.5 * (ends[k] + ends[k + 1]) for k in range(n)]
    forced = [g(m) == g(m - 90.0) for m in mids]
    segs = []                           # (start, value) over [brk[0], brk[0] + 180)
    for k in range(n):
        if forced[k]:
            segs.append((ends[k], g(mids[k])))
            continue
        vl = g(mids[k - 1]) if k > 0 else -g(mids[n - 1])
        vr = g(mids[k + 1]) if k < n - 1 else -g(mids[0])
        cnt = rng.choice((0, 2, 4)) if vl == vr else rng.choice((1, 3))
        pos = sorted(rng.uniform(ends[k], ends[k + 1]) for _ in range(cnt))
        v = vl
        segs.append((ends[k], v))
        for p in pos:
            v = -v
            segs.append((p, v))
        assert v == vr

    def f(x):
        m = math.floor((x - brk[0]) / D)
        y = x - D * m
        v = [val for st, val in segs if st <= y][-1]
        return v * (-1) ** m

    fj = [(segs[i][0], (segs[i][1] - segs[i - 1][1]) // 2) for i in range(1, len(segs)) if segs[i][1] != segs[i - 1][1]]
    gj = [(u, -g(u - 1e-9)) for u in sg]
    return f, g, fj, gj


def check_random_pairs(trials=2000, seed=1):
    rng = random.Random(seed)
    bad = dict(X=0, Ji=0, Jii=0, const=0, formula=0)
    values = {}
    for _ in range(trials):
        f, g, fj, gj = random_pair(rng)
        for _ in range(40):
            th = rng.uniform(0, 360)
            if f(th) * (g(th) - g(th + 90)) + f(th + 90) * (g(th) + g(th + 90)) != 2:
                bad["X"] += 1
        bad["Ji"] += sum(1 for tau, _ in fj if g(tau) != g(tau + 90))
        bad["Jii"] += sum(1 for sg, _ in gj if f(sg) != f(sg - 90))
        pr = pairs_in_Bprime(fj, gj)
        ths = {theta(pr, 0.123 + D * i / 41) for i in range(41)}
        if len(ths) != 1:
            bad["const"] += 1
        th0 = ths.pop()
        nu = sum(f(sg) * (1 if dg > 0 else -1) for sg, dg in gj)
        if 4 * th0 != 1 + nu:
            bad["formula"] += 1
        values[(len(gj), th0)] = values.get((len(gj), th0), 0) + 1
    return bad, values


# ---------- 3. Lemma 5 ----------
def check_rectangles(trials=200, seed=2):
    rng = random.Random(seed)
    bad = 0
    for _ in range(trials):
        for eps in (1, -1):
            tb = rng.uniform(0, D)
            x = sorted(rng.uniform(0, 90.0) for _ in range(3))
            ta, s1, s2 = tb + x[0], tb + x[1], tb + x[2]
            if eps == 1:
                sA = 0.5 * (s2 - 90.0 + tb)
                t0 = 0.5 * (s2 + sA + 90.0)
                gjumps = [sA, s1, s2]
            else:
                sC = 0.5 * (ta + 90.0 + s1 + 90.0)
                t0 = 0.5 * (sC + s1 + 90.0)
                gjumps = [s1, s2, sC]
            g = lambda y: odd_value(y, gjumps, 1)
            f = lambda y: odd_value(y, [tb, ta, t0], 1)
            ok = all(f(th) * (g(th) - g(th + 90)) + f(th + 90) * (g(th) + g(th + 90)) == 2
                     for th in (360.0 * (i + 0.37) / 720 for i in range(720)))
            fj = [(tb, -1), (ta, 1), (t0, -1)]
            gj = [(u, -g(u - 1e-9)) for u in gjumps]
            pr = sorted((round(a, 9), round(b, 9), sgn) for a, b, sgn in pairs_in_Bprime(fj, gj))
            want = sorted([(round(ta, 9), round(s1, 9), eps), (round(tb, 9), round(s1, 9), -eps),
                           (round(ta, 9), round(s2, 9), -eps), (round(tb, 9), round(s2, 9), eps)])
            ok = ok and pr == want and all(theta(pairs_in_Bprime(fj, gj), 0.5 + 7.3 * i) == 0 for i in range(25))
            bad += not ok
    return bad


if __name__ == "__main__":
    print("1. rho, W closed form, (1/4) window integral at t = 0, 20, 50, 85, 100, 160 degrees")
    worst = 0.0
    for rho in (1.0, 0.5, 0.173, 0.1, 0.05, 0.02):
        c, s, _ = setting(rho)
        W = (1 - quarter_perimeter(c * c, s * s)) / 4
        vals = [window_integral(rho, math.radians(t)) for t in (0, 20, 50, 85, 100, 160)]
        worst = max(worst, max(abs(v - W) for v in vals))
        print(f"   {rho:<6} {W:.10f}  " + " ".join(f"{v:.10f}" for v in vals))
    print(f"   largest deviation: {worst:.2e}")
    print("   per(c,s)/4 on the unit circle:",
          ", ".join(f"rho={r}: {quarter_perimeter(*setting(r)[:2]):.8f}" for r in (1.0, 0.173, 0.02)))
    bad, values = check_random_pairs()
    print("2. failures on 2000 random pairs:", bad)
    print("   counts by (jumps of g, Theta):", dict(sorted(values.items())))
    print("3. failures on 200 random rectangles, both signs:", check_rectangles())
    ok = worst < 1e-7 and not any(bad.values()) and check_rectangles(trials=50, seed=3) == 0
    print("RESULT:", "ALL PASS" if ok else "FAIL")
