# Exact verifier.
#
# D  grid certificates          (standard library only, exact rational arithmetic)
# B  closed-form certificates   (python-flint balls, only for the elliptic integral)
# C  6 x 6 counterexample       (standard library only, exact rational arithmetic)
#
# No floating-point number enters any accept/reject decision; floats are used only to print decimals.
import glob
import json
import os
import sys
import time
from fractions import Fraction as Fr
from functools import cmp_to_key
from itertools import accumulate, combinations, product
from math import isqrt, lcm

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
CERT = os.path.join(HERE, "..", "certificates")

ALL_OK = True


def report(name, ok, info=""):
    global ALL_OK
    ALL_OK = ALL_OK and bool(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}{'  ' + info if info else ''}", flush=True)
    return bool(ok)


def dec(q, digits=9):
    """Decimal string of a rational, rounded down (display only)."""
    q = Fr(q)
    n = q.numerator * 10 ** digits // q.denominator
    sign = "-" if n < 0 else ""
    if n < 0:
        n = -n
    return f"{sign}{n // 10 ** digits}.{n % 10 ** digits:0{digits}d}"


def sqrt_low(q, digits=12):
    """Rational lower bound of sqrt(q)."""
    q = Fr(q)
    return Fr(isqrt(q.numerator * 10 ** (2 * digits) // q.denominator), 10 ** digits)


def load(name):
    with open(os.path.join(CERT, name), encoding="utf-8") as f:
        return json.load(f)


# --------------------------------------------------------------------------------------------------
# Rigorous enclosures of pi, cos and sin at rational multiples of pi
# --------------------------------------------------------------------------------------------------
SCALE = 10 ** 40


def arctan_inv(n, terms):
    """Lower and upper bound of arctan(1/n): consecutive partial sums of an alternating series."""
    s = Fr(0)
    for k in range(terms):
        prev = s
        s += Fr((-1) ** k, (2 * k + 1) * n ** (2 * k + 1))
    return min(prev, s), max(prev, s)


def pi_bounds():
    """Machin: pi = 16 arctan(1/5) - 4 arctan(1/239); rounded outward to 45 digits."""
    a, b = arctan_inv(5, 40), arctan_inv(239, 14)
    lo, hi = 16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0]
    T = 10 ** 45
    lo = Fr(lo.numerator * T // lo.denominator, T)
    hi = Fr(-(-hi.numerator * T // hi.denominator), T)
    assert lo < hi and hi - lo < Fr(1, 10 ** 44)
    return lo, hi


PI_LO, PI_HI = pi_bounds()


def cos_taylor(x, last):
    """Partial sum of the cosine series up to x^(2 last), as an integer pair (numerator, denominator).
    The remainder has the sign of the first omitted term: last odd gives a lower bound, last even an upper bound."""
    a, b = x.numerator ** 2, x.denominator ** 2
    n, d = 1, 1
    for k in range(last, 0, -1):                       # s <- 1 - x²/((2k-1)(2k)) s
        d *= b * (2 * k - 1) * (2 * k)
        n = d - a * n
    return n, d


def cos_pi(num, den):
    """Integers (lo, hi) with lo/SCALE <= cos(pi num/den) <= hi/SCALE."""
    q = Fr(num, den)
    assert 0 <= q <= 1
    if q > Fr(1, 2):
        lo, hi = cos_pi((1 - q).numerator, (1 - q).denominator)
        return -hi, -lo
    lo = cos_taylor(q * PI_HI, 21)        # cos decreases on [0, pi/2 + tiny], so use the upper end of the angle
    hi = cos_taylor(q * PI_LO, 20)
    return lo[0] * SCALE // lo[1], -(-hi[0] * SCALE // hi[1])


def sin_pi(num, den):
    """sin(pi q) = cos(pi |1/2 - q|)."""
    q = abs(Fr(1, 2) - Fr(num, den))
    return cos_pi(q.numerator, q.denominator)


# --------------------------------------------------------------------------------------------------
# Hull rule
# --------------------------------------------------------------------------------------------------
TAN10 = Fr(176, 1000)       # smaller than tan(10 degrees); checked below


def cross(p, q):
    return p[0] * q[1] - p[1] * q[0]


def dot(p, q):
    return p[0] * q[0] + p[1] * q[1]


def hull(name, points):
    """Points in increasing angle from (1,0) to the diagonal; returns min dist² of the origin to the lines."""
    ok = points[0] == (1, 0) and points[-1][0] == points[-1][1] > 0
    ok = ok and all(c >= s >= 0 and c > 0 for c, s in points)
    ok = ok and 1 / (1 + TAN10 ** 2) > Fr(cos_pi(1, 18)[1], SCALE) ** 2          # TAN10 < tan(10 degrees)
    ok = report(f"{name}: endpoints on the axis and on the diagonal, all points in 0 <= s <= c", ok)
    gaps = all(cross(p, q) > 0 and dot(p, q) > 0 and cross(p, q) < TAN10 * dot(p, q)
               for p, q in zip(points, points[1:]))
    ok = report(f"{name}: angles strictly increasing, gaps below 10 degrees", gaps) and ok
    d2 = [cross(p, q) ** 2 / ((q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2) for p, q in zip(points, points[1:])]
    rho2 = min(d2)
    t = d2.index(rho2)
    rho = sqrt_low(rho2)
    assert rho * rho <= rho2
    print(f"      {name}: rho² = min over {len(d2)} edges, attained at edge {t}; certified radius rho >= {dec(rho, 9)}")
    return ok, rho


# --------------------------------------------------------------------------------------------------
# Part D: grid certificates
# --------------------------------------------------------------------------------------------------
TRIG = {}
Q = 10 ** 30


def trig_table(N):
    """Rational approximations of cos(k pi/N), sin(k pi/N) with denominator Q and error at most 1/Q."""
    if N not in TRIG:
        C, S = [], []
        for k in range(N):
            for out, (lo, hi) in ((C, cos_pi(k, N)), (S, sin_pi(k, N))):
                m = (lo + hi) * Q // (2 * SCALE)
                # |value - m/Q| <= 1/Q, checked on the enclosure
                assert (m - 1) * SCALE <= lo * Q and hi * Q <= (m + 1) * SCALE and lo <= hi
                out.append(m)
        TRIG[N] = C, S
    return TRIG[N]


def check_code(code, N):
    """[first sign, p1, p2, ...] with 0 < p1 < p2 < ... < N: sign changes between positions p-1 and p."""
    pos = code[1:]
    if code[0] not in (1, -1) or any(not 0 < p < N for p in pos) or any(a >= b for a, b in zip(pos, pos[1:])):
        raise ValueError("bad sign vector")


def signs(code, N):
    check_code(code, N)
    out, cur, ch = [], code[0], set(code[1:])
    for k in range(N):
        if k in ch:
            cur = -cur
        out.append(cur)
    return out


def decode_grid(cert):
    """Exact data of a certificate: N, den, c, s and the list of (y, p_y, t_y), p_y and t_y in units of 1/den."""
    N, den = cert["N"], cert["den"]
    rows = []
    for e in cert["bob"]:
        y = signs(e["y"], N)
        d = [0] * N                                  # t_y = sum_j w_j u_j, accumulated through differences
        for w, code in e["t"]:
            check_code(code, N)
            cur = w * code[0]
            d[0] += cur
            for p in code[1:]:
                d[p] -= 2 * cur
                cur = -cur
        t = list(accumulate(d))
        rows.append((y, e["p"], t))
    return N, den, Fr(cert["c"]), Fr(cert["s"]), rows


LANE = 128


def pack(v):
    """The integer sum_k v_k 2^(LANE k).  Packing is linear, so exact sums can be done on packed vectors."""
    return sum(x << (LANE * k) for k, x in enumerate(v))


def unpack(z, N):
    """Inverse of pack for entries smaller than 2^(LANE-1) in absolute value."""
    half = 1 << (LANE - 1)
    z += pack([half] * N)
    if z < 0 or z >> (LANE * N):
        raise ValueError("lane overflow")
    return [((z >> (LANE * k)) & ((1 << LANE) - 1)) - half for k in range(N)]


def model_matrix(N, rows):
    """C''_kl = sum_y t_y,k y_l in units of 1/den, as a list of columns l."""
    if sum(p for _, p, _ in rows) >= 1 << (LANE - 1):         # |C''_kl| <= sum p: no lane can overflow
        raise ValueError("weights too large")
    cols = [0] * N
    for y, _, t in rows:
        z = pack(t)
        for l in range(N):
            cols[l] += z if y[l] > 0 else -z
    return [unpack(z, N) for z in cols]


def check_grid(N, den, c, s, rows):
    """(ok, info): p_y >= 0, |t_y,i| <= p_y and sum p_y + sum |G - C''| <= 1, all exact."""
    if not all(type(x) is int for _, p, t in rows for x in [p, *t]) or den <= 0 or c < 0 or s < 0 \
            or any(len(y) != N or len(t) != N for y, _, t in rows):
        return False, "malformed"
    if not all(p >= 0 and all(-p <= x <= p for x in t) for _, p, t in rows):
        return False, "some p_y < 0 or |t_y,i| > p_y"
    CC = model_matrix(N, rows)
    cosN, sinN = trig_table(N)
    D = lcm(c.denominator, s.denominator, den) * Q * Q
    fc, fs, f = D // (c.denominator * Q * Q) * c.numerator, D // (s.denominator * Q * Q) * s.numerator, D // den
    S = 0
    for k in range(N):
        for l in range(N):
            S += abs(fc * cosN[k] * cosN[l] + fs * sinN[k] * sinN[l] - f * CC[l][k])
    # replacing cos, sin by the table changes each entry by at most (c + s)(2/Q + 1/Q²)
    resid = Fr(S, D) + N * N * (c + s) * (Fr(2, Q) + Fr(1, Q * Q))
    total = Fr(sum(p for _, p, _ in rows), den)
    ok = total + resid <= 1
    return ok, f"sum p = {dec(total, 10)}, residual <= {float(resid):.2e}, slack = {float(1 - total - resid):.2e}"


def part_D():
    files = sorted(glob.glob(os.path.join(CERT, "grid_N*_*.json")))
    if not files:
        report("D: grid certificates present", False)
        return
    pts, cos2 = [], {}
    first = None
    for f in files:
        cert = load(os.path.basename(f))
        data = decode_grid(cert)
        N, den, c, s, rows = data
        ok, info = check_grid(*data)
        nt = sum(len(e["t"]) for e in cert["bob"])
        report(f"D1/D2 {os.path.basename(f)}", ok,
               f"(c,s) = ({dec(c, 9)}, {dec(s, 9)}), {len(rows)} Bob vectors, {nt} terms, {info}")
        if N not in cos2:
            lo = cos_pi(1, 2 * N)[0]
            cl = Fr(lo * 10 ** 15 // SCALE, 10 ** 15)
            cos2[N] = Fr((cl * cl).numerator * 10 ** 15 // (cl * cl).denominator, 10 ** 15)
            report(f"D3 COS2_LOW for N = {N}", 0 < cos2[N] <= Fr(lo, SCALE) ** 2 and lo > 0, f"{dec(cos2[N], 15)}")
        if ok:
            pts.append((cos2[N] * c, cos2[N] * s))
        if first is None:
            first = data
            naive = [[sum(t[k] * y[l] for y, _, t in rows) for k in range(N)] for l in range(N)]
            report("D1 packed arithmetic agrees with the entry-by-entry sum on the first certificate",
                   naive == model_matrix(N, rows))
    pts.sort(key=cmp_to_key(lambda p, q: -1 if cross(p, q) > 0 else (1 if cross(p, q) < 0 else 0)))
    ok, rho = hull("D4 grid hull (Krivine point not used)", [(Fr(1), Fr(0))] + pts)
    ok = ok and len(pts) == len(files)
    N, den, c, s, rows = first
    bad, info = check_grid(N, den, c * Fr(1001, 1000), s * Fr(1001, 1000), rows)
    report("D5 negative control: target times 1.001 is rejected", not bad, info)
    clipped = [(y, p * 999, [max(-p * 999, min(p * 999, x * 1000)) for x in t]) for y, p, t in rows]
    bad, info = check_grid(N, den * 1000, c, s, clipped)
    report("D5 negative control: weights times 0.999 (t clipped) are rejected", not bad, info)
    unclipped = [(y, p * 999, [x * 1000 for x in t]) for y, p, t in rows]
    bad, info = check_grid(N, den * 1000, c, s, unclipped)
    report("D5 negative control: weights times 0.999 (t not clipped) are rejected", not bad, info)
    if ok:
        print(f"CERTIFIED RADIUS, GRID CERTIFICATES (N = {sorted(cos2)}): {dec(rho, 9)}")


# --------------------------------------------------------------------------------------------------
# Part B: closed-form certificates (python-flint balls)
# --------------------------------------------------------------------------------------------------
KRIVINE = (Fr(7071, 10000), Fr(7071, 10000))


def part_B_closed():
    from flint import acb, arb, ctx, fmpq
    ctx.prec = 128

    def ball(q):
        return arb(fmpq(q.numerator, q.denominator))

    def upper(x):
        man, exp = x.upper().man_exp()
        man, exp = int(man), int(exp)
        return Fr(man * 2 ** exp) if exp >= 0 else Fr(man, 2 ** -exp)

    def by_elliptic(p, q):
        """L(p,q) = p E(1 - (q/p)²), E(m) = int_0^(pi/2) sqrt(1 - m sin² t) dt."""
        return ball(p) * acb.elliptic_e(acb(ball(1 - (q / p) ** 2))).real

    def by_integral(p, q):
        """L(p,q) by rigorous integration of sqrt(p² cos² t + q² sin² t) over [0, pi/2]."""
        p2, q2 = acb(ball(p * p)), acb(ball(q * q))
        return acb.integral(lambda z, d: (p2 * z.cos() ** 2 + q2 * z.sin() ** 2).sqrt(analytic=d),
                            acb(0), acb(arb.pi() / 2)).real

    certs = load("closed_form.json")
    pts, ok_all, worst = [], True, Fr(0)
    for i, e in enumerate(certs):
        c, s, r = Fr(e["c"]), Fr(e["s"]), Fr(e["r"])
        ok = 0 <= r <= s <= c and r < c
        if ok:
            for L in (by_elliptic, by_integral):         # both enclosures must satisfy the inequality
                up = upper(arb(2).sqrt() * ball(r) + L(c - r, s - r))
                worst = max(worst, up)
                ok = ok and up <= 1
            ok = ok and by_elliptic(c - r, s - r).overlaps(by_integral(c - r, s - r))
        if not ok:
            report(f"B5 closed-form certificate {i}", False)
        else:
            pts.append((c, s))
        ok_all = ok_all and ok
    report(f"B5 closed-form certificates: 0 <= r <= s <= c and sqrt(2) r + L(c-r, s-r) <= 1", ok_all and len(certs) > 0,
           f"{len(certs)} certificates, largest upper bound {dec(worst, 9)}, elliptic integral and direct integration agree")
    report("B6 Krivine point (7071/10000, 7071/10000)", 2 * 7071 ** 2 <= 10000 ** 2)
    ok, rho = hull("B6 closed-form hull", [(Fr(1), Fr(0))] + pts + [KRIVINE])
    if ok and ok_all:
        print(f"CERTIFIED RADIUS, CLOSED FORM: {dec(rho, 9)}")


# --------------------------------------------------------------------------------------------------
# Part C: list-wise CHSH is not sufficient
# --------------------------------------------------------------------------------------------------
def part_C():
    d = load("counterexample.json")
    a = [tuple(Fr(z) for z in v) for v in d["a"]]
    b = [tuple(Fr(z) for z in v) for v in d["b"]]
    c, s, M = Fr(d["c"]), Fr(d["s"]), [[Fr(z) for z in row] for row in d["M"]]
    m, n = len(a), len(b)
    report("C  six rational unit vectors on each side, c >= s > 0", m == n == 6 and c >= s > 0 and
           all(v[0] ** 2 + v[1] ** 2 == 1 for v in a + b) and len(M) == m and all(len(row) == n for row in M))
    C = [[c * x[0] * y[0] + s * x[1] * y[1] for y in b] for x in a]
    top = max(abs(z) for row in C for z in row)
    report("C  all entries at most 1 in absolute value", top <= 1, f"largest {dec(top, 9)}")
    worst = max(max(abs(C[i][j] + C[i][l]) + abs(C[k][j] - C[k][l]), abs(C[i][j] - C[i][l]) + abs(C[k][j] + C[k][l]))
                for i in range(m) for k in range(m) if i != k for j, l in combinations(range(n), 2))
    report("C  every CHSH inequality on the lists", worst <= 2, f"largest value {dec(worst, 9)} <= 2")
    local = max(sum(abs(sum(M[i][j] * x[i] for i in range(m))) for j in range(n)) for x in product((1, -1), repeat=m))
    value = sum(M[i][j] * C[i][j] for i in range(m) for j in range(n))
    report("C  sum M_ij C_ij exceeds the local bound of M", value > local > 0,
           f"value {dec(value, 9)}, local bound {local}, violation ratio {dec(value / local, 9)}")
    r2 = c * c + s * s
    report("C  c² + s² > 1", r2 > 1, f"c = {c}, s = {s}, c² + s² = {dec(r2, 9)}")
    print(f"      exact violation (value - local bound) = {value - local}")


def main():
    t0 = time.time()
    part_D()
    part_B_closed()
    part_C()
    print(f"RESULT: {'ALL PASS' if ALL_OK else 'FAIL'}")
    print(f"time {time.time() - t0:.0f} s", file=sys.stderr)


if __name__ == "__main__":
    main()
