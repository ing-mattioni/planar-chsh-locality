# Generator of the 6 x 6 matrix that satisfies every CHSH inequality on the lists but is not local
# (floating-point search, exact rational output; the example is checked exactly by verify.py).
#
# Start: a random instance (angles in degrees below) whose local value is 1.0008.  Alternate between the dual
# functional M of the local-value linear programme and a random ascent of <M, C> over the angles, with C
# rescaled so that its largest CHSH value is 2.  Then replace the unit vectors by rational points.
import json
import os
import sys
from fractions import Fraction as Fr
from itertools import combinations, product
from math import floor, tan
import numpy as np
from scipy.optimize import linprog

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
A0 = [70.8, 177.2, 10.6, 162.1, 52.6, 117.3]
B0 = [111.8, 150.4, 105.7, 177.5, 24.3, 131.5]
PHI0 = 18.77

U = np.array([(1,) + t for t in product([1, -1], repeat=5)])
V = np.array(list(product([1, -1], repeat=6)))
COLS = np.array([np.outer(u, v).ravel() for u in U for v in V], float).T
P = np.array(list(combinations(range(6), 2)))


def chsh(C):
    """Half of the largest CHSH value, or the largest entry if that is larger."""
    a, b = C[P[:, 0]], C[P[:, 1]]
    a1, a2, b1, b2 = a[:, P[:, 0]], a[:, P[:, 1]], b[:, P[:, 0]], b[:, P[:, 1]]
    return max((abs(a1 + a2) + abs(b1 - b2)).max() / 2, (abs(a1 - a2) + abs(b1 + b2)).max() / 2, abs(C).max())


def matrix(x):
    C = np.cos(x[12]) * np.outer(np.cos(x[:6]), np.cos(x[6:12])) + np.sin(x[12]) * np.outer(np.sin(x[:6]), np.sin(x[6:12]))
    return C / chsh(C)


def local_value(C):
    r = linprog(np.ones(COLS.shape[1]), A_eq=COLS, b_eq=C.ravel(), bounds=(0, None), method="highs")
    return r.fun, r.eqlin.marginals.reshape(6, 6)


def climb(x, rng):
    f, M = local_value(matrix(x))
    print(f"start: local value {f:.6f}")
    for _ in range(60):
        g, step, fails = (M * matrix(x)).sum(), 0.05, 0
        while step > 1e-7:
            y = x + step * rng.standard_normal(13) * (rng.random(13) < rng.choice([0.15, 0.4, 1.0]))
            y[12] = min(max(y[12], 0.01), np.pi / 4)
            h = (M * matrix(y)).sum()
            if h > g:
                x, g, step, fails = y, h, step * 1.5, 0
            else:
                fails += 1
                if fails > 80:
                    step, fails = step / 2, 0
        f1, M = local_value(matrix(x))
        if f1 < f + 1e-9:
            break
        f = f1
    print(f"end: local value {f1:.6f}")
    return x, M


def rational_point(angle, den):
    """Rational point of the unit circle near (cos angle, sin angle), from the tangent or cotangent of angle/2."""
    if abs(tan(angle / 2)) <= 1:
        t = Fr(round(tan(angle / 2) * den), den)
        return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    t = Fr(round(den / tan(angle / 2)), den)
    return (t * t - 1) / (1 + t * t), 2 * t / (1 + t * t)


def exact_chsh(C):
    return max(max(abs(C[i][j] + C[i][l]) + abs(C[k][j] - C[k][l]), abs(C[i][j] - C[i][l]) + abs(C[k][j] + C[k][l]))
               for i in range(6) for k in range(6) if i != k for j, l in combinations(range(6), 2))


x, M = climb(np.r_[np.deg2rad(A0), np.deg2rad(B0), np.deg2rad(PHI0)], np.random.default_rng(1))
# the dual optimum is a vertex with entries in {0, ±w}: scale to integers
w = abs(M[abs(M) > 1e-7]).min()
M = [[round(float(z)) for z in row] for row in M / w]
bound = max(sum(abs(sum(M[i][j] * u[i] for i in range(6))) for j in range(6)) for u in product((1, -1), repeat=6))
print("M =", M, "local bound", bound)
for den in (20, 30, 40, 50, 100, 200, 1000):
    a = [rational_point(float(t), den) for t in x[:6]]
    b = [rational_point(float(t), den) for t in x[6:12]]
    best = None
    for q in range(1, den + 1):                       # ratio s/c with a small denominator
        ratio = Fr(q, den)
        if abs(float(ratio) - np.tan(x[12])) > 0.05:
            continue
        C = [[u[0] * v[0] + ratio * u[1] * v[1] for v in b] for u in a]
        top = max(exact_chsh(C) / 2, max(abs(z) for row in C for z in row))
        c = Fr(floor(Fr(999999, 1000000) / top * 10 ** 6), 10 ** 6)
        val = c * sum(M[i][j] * C[i][j] for i in range(6) for j in range(6)) / bound
        if best is None or val > best[0]:
            best = (val, c, ratio * c)
    print(f"denominator {den}: violation ratio {float(best[0]):.6f}, c = {best[1]}, s = {best[2]}, "
          f"c² + s² = {float(best[1] ** 2 + best[2] ** 2):.6f}")
    if best[0] > Fr(1012, 1000):
        break
out = {"a": [[str(z) for z in v] for v in a], "b": [[str(z) for z in v] for v in b],
       "c": str(best[1]), "s": str(best[2]), "M": M}
with open(os.path.join(HERE, "..", "certificates", "counterexample.json"), "w", encoding="utf-8", newline="\n") as f:
    json.dump(out, f, indent=1)
