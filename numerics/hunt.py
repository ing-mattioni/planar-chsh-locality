# Hunt for a violation of the conjecture: C_ij = c cos a_i cos b_j + s sin a_i sin b_j with c^2+s^2 = 1.
import sys, itertools, time
import numpy as np
from scipy.optimize import linprog
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
m = int(sys.argv[1]); n = int(sys.argv[2]); seed = int(sys.argv[3]); budget = float(sys.argv[4])
rng = np.random.default_rng(seed)
us = [np.array([1] + list(t)) for t in itertools.product([1, -1], repeat=m - 1)]
vs = [np.array(t) for t in itertools.product([1, -1], repeat=n)]
cols = np.array([np.outer(u, v).ravel() for u in us for v in vs], dtype=float).T
ones = np.ones(cols.shape[1])
def val(par):
    ph = par[0]; al = par[1:1 + m]; be = par[1 + m:]
    C = np.cos(ph) * np.outer(np.cos(al), np.cos(be)) + np.sin(ph) * np.outer(np.sin(al), np.sin(be))
    res = linprog(ones, A_eq=cols, b_eq=C.ravel(), bounds=(0, None), method="highs")
    return res.fun
best = (0, None); t0 = time.time(); it = 0
while time.time() - t0 < budget:
    par = np.r_[rng.uniform(0.05, np.pi / 4 - 0.02), rng.uniform(0, np.pi, m + n)]
    cur = val(par); step = 0.3
    for k in range(400):
        if time.time() - t0 > budget: break
        cand = par + step * rng.standard_normal(par.size) * (rng.random(par.size) < 0.4)
        cand[0] = min(max(cand[0], 0.01), np.pi / 4)
        v = val(cand)
        if v > cur + 1e-12: par, cur = cand, v
        else: step = max(step * 0.97, 1e-4)
    it += 1
    if cur > best[0]:
        best = (cur, par.copy()); print(f"start {it}: local value {cur:.10f}  phi={np.rad2deg(par[0]):.3f} deg", flush=True)
print("BEST", best[0]); print("params", best[1].tolist())
