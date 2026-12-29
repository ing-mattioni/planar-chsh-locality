# Test: is every rank-2 real matrix that satisfies all CHSH inequalities in conv{u v^T}?
import sys, itertools, time
import numpy as np
from scipy.optimize import linprog
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

def chsh_max(C):
    m, n = C.shape; best = 0.0
    for i in range(m):
        for k in range(i + 1, m):
            for j in range(n):
                for l in range(j + 1, n):
                    a, b, c, d = C[i, j], C[i, l], C[k, j], C[k, l]
                    best = max(best, abs(a + b) + abs(c - d), abs(a - b) + abs(c + d))
    return best

def local_value(C, cols=None):
    m, n = C.shape
    if cols is None:
        us = [np.array([1] + list(t)) for t in itertools.product([1, -1], repeat=m - 1)]
        vs = [np.array(t) for t in itertools.product([1, -1], repeat=n)]
        cols = np.array([np.outer(u, v).ravel() for u in us for v in vs], dtype=float).T
    res = linprog(np.ones(cols.shape[1]), A_eq=cols, b_eq=C.ravel(), bounds=(0, None), method="highs")
    return res.fun, cols

rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 0)
m = int(sys.argv[1]); n = int(sys.argv[1]); trials = int(sys.argv[2])
cols = None; worst = 0; t0 = time.time(); hist = []
for t in range(trials):
    kind = t % 4
    if kind == 0:      # generic rank 2
        X = rng.standard_normal((m, 2)); E = rng.standard_normal((n, 2))
    elif kind == 1:    # unit vectors times ellipse
        al = rng.uniform(0, np.pi, m); be = rng.uniform(0, np.pi, n); ph = rng.uniform(0, np.pi / 4)
        X = np.c_[np.cos(al), np.sin(al)]; E = np.c_[np.cos(ph) * np.cos(be), np.sin(ph) * np.sin(be)]
    elif kind == 2:    # lengths spread over orders of magnitude
        X = rng.standard_normal((m, 2)) * np.exp(rng.standard_normal((m, 1))); E = rng.standard_normal((n, 2)) * np.exp(rng.standard_normal((n, 1)))
    else:              # few directions, clustered
        X = rng.standard_normal((m, 2)); X[:, 1] *= rng.uniform(0, 1); E = rng.standard_normal((n, 2)); E[:, 0] *= rng.uniform(0, 1)
    C = X @ E.T
    C *= 1.0 / max(chsh_max(C) / 2.0, np.abs(C).max())
    val, cols = local_value(C, cols)
    hist.append(val)
    if val > worst:
        worst = val; print(f"trial {t} kind {kind}: local value {val:.9f}", flush=True)
        if val > 1 + 1e-7:
            np.save(f"counter_{m}_{t}.npy", C); print("COUNTEREXAMPLE", C.tolist(), flush=True)
print(f"m=n={m}: {trials} trials, max local value {max(hist):.9f}, fraction with value>0.999: {np.mean(np.array(hist) > 0.999):.3f}, time {time.time()-t0:.0f}s")
