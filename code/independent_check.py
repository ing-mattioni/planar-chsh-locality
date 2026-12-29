# Independent check of the grid certificates (second implementation, written separately from verify.py).
# Trigonometry: Arb balls (python-flint). Model matrix: exact 64-bit integer arithmetic with overflow guard.
# Usage: python independent_check.py <folder with grid_N*_*.json>
import glob
import json
import os
import sys
from fractions import Fraction as Fr

import numpy as np
from flint import arb, ctx, fmpq

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
ctx.prec = 200


def q2arb(q):
    q = Fr(q)
    return arb(fmpq(q.numerator, q.denominator))


def sign_vector(code, N):
    first, changes = code[0], code[1:]
    assert first in (1, -1) and all(type(p) is int and 0 < p < N for p in changes)
    assert all(a < b for a, b in zip(changes, changes[1:]))
    v, cur, ch = [], first, set(changes)
    for k in range(N):
        if k in ch:
            cur = -cur
        v.append(cur)
    return v


def check_file(path):
    with open(path, encoding="utf-8") as f:
        cert = json.load(f)
    N, den = cert["N"], cert["den"]
    c, s = Fr(cert["c"]), Fr(cert["s"])
    assert type(N) is int and type(den) is int and den > 0 and c >= s >= 0
    Y, T, P = [], [], []
    for e in cert["bob"]:
        p = e["p"]
        assert type(p) is int and p >= 0
        t = [0] * N
        for w, code in e["t"]:
            assert type(w) is int
            u = sign_vector(code, N)
            for k in range(N):
                t[k] += w * u[k]
        assert all(-p <= x <= p for x in t), "|t| > p"
        Y.append(sign_vector(e["y"], N))
        T.append(t)
        P.append(p)
    total = sum(P)
    assert total < 2 ** 62                       # every partial sum of the matrix product fits in int64
    Cm = np.array(T, dtype=np.int64).T @ np.array(Y, dtype=np.int64)        # Cm[k, l] = sum_y t_y,k y_l
    cos = [(arb.pi() * k / N).cos() for k in range(N)]
    sin = [(arb.pi() * k / N).sin() for k in range(N)]
    ca, sa, da = q2arb(c), q2arb(s), arb(den)
    resid = arb(0)
    for k in range(N):
        for l in range(N):
            resid += abs(ca * cos[k] * cos[l] + sa * sin[k] * sin[l] - arb(int(Cm[k, l])) / da)
    lhs = q2arb(Fr(total, den)) + resid
    ok = bool(lhs <= 1)                          # True only if the whole ball is <= 1
    return ok, N, c, s, len(P), float(Fr(total, den)), float(resid.upper())


def main():
    files = sorted(glob.glob(os.path.join(sys.argv[1], "grid_N*_*.json")))
    pts, all_ok = [], True
    for f in files:
        try:
            ok, N, c, s, nb, tot, res = check_file(f)
        except (ValueError, AssertionError, KeyError) as err:
            print(f"FAIL  {os.path.basename(f)}  unreadable or malformed: {err!r}", flush=True)
            all_ok = False
            continue
        all_ok = all_ok and ok
        print(f"{'PASS' if ok else 'FAIL'}  {os.path.basename(f)}  N={N}  (c,s)=({float(c):.9f},{float(s):.9f})  "
              f"|(c,s)|={float(c * c + s * s) ** 0.5:.9f}  Bob vectors={nb}  sum p={tot:.10f}  residual<={res:.2e}",
              flush=True)
        if ok:
            f2 = ((arb.pi() / (2 * N)).cos() ** 2)
            pts.append((f2 * q2arb(c), f2 * q2arb(s), Fr(s, c)))
    pts.sort(key=lambda p: p[2])
    chain = [(arb(1), arb(0))] + [(p[0], p[1]) for p in pts]
    rho = None
    for (x1, y1), (x2, y2) in zip(chain, chain[1:]):
        cross = x1 * y2 - y1 * x2
        assert cross > 0
        d = cross / ((x2 - x1) ** 2 + (y2 - y1) ** 2).sqrt()
        rho = d if rho is None else rho.min(d)
    diag = bool(pts) and pts[-1][2] == 1
    print(f"files: {len(files)}, accepted: {len(pts)}, last point on the diagonal: {diag}")
    if rho is not None:
        print(f"radius from the accepted points (lower end of the ball): {float(rho.lower()):.9f}")
    print("RESULT:", "ALL PASS" if all_ok and diag and len(pts) == len(files) else "INCOMPLETE OR FAIL")


if __name__ == "__main__":
    main()
