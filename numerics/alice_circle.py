# Alice: all unit vectors (fine grid). Bob: n arbitrary planar vectors e_j.
# kappa = least t with (a.e_j)_j in t*conv{sign matrices} for all a ; delta = CHSH value.
# Conjecture to test: kappa == delta.
import sys, itertools, time
import numpy as np
from scipy.optimize import linprog
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
n = int(sys.argv[1]); trials = int(sys.argv[2]); KA = int(sys.argv[3]); seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
rng = np.random.default_rng(seed)
Y = np.array([[1] + list(t) for t in itertools.product([1, -1], repeat=n - 1)], dtype=float)  # patterns, first +1
P = Y.shape[0]
def delta(E, grid=20000):
    th = np.pi * np.arange(grid) / grid
    H = np.max(np.abs(E @ np.vstack([np.cos(th), np.sin(th)])), axis=0)   # support function of conv{+-e_j}
    half = grid // 2
    d2 = H[:half] ** 2 + H[half:] ** 2
    return float(np.sqrt(d2.max())), float(th[int(np.argmax(d2))])
def kappa(E, al):
    A = np.c_[np.cos(al), np.sin(al)]; m = len(al)
    C = A @ E.T                                   # m x n
    # variables: pi (P), tau (m*P) ; minimise sum pi ; sum_y tau[i,y] Y[y,j] = C[i,j] ; |tau[i,y]| <= pi[y]
    nv = P + m * P
    c = np.r_[np.ones(P), np.zeros(m * P)]
    Aeq = np.zeros((m * n, nv)); beq = C.ravel()
    for i in range(m):
        for j in range(n):
            Aeq[i * n + j, P + i * P: P + (i + 1) * P] = Y[:, j]
    rows = []; 
    Aub = np.zeros((2 * m * P, nv))
    k = 0
    for i in range(m):
        for y in range(P):
            Aub[k, P + i * P + y] = 1; Aub[k, y] = -1; k += 1
            Aub[k, P + i * P + y] = -1; Aub[k, y] = -1; k += 1
    bounds = [(0, None)] * P + [(None, None)] * (m * P)
    res = linprog(c, A_ub=Aub, b_ub=np.zeros(2 * m * P), A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
    return res.fun
worst = -1; t0 = time.time()
for t in range(trials):
    kind = t % 3
    if kind == 0: E = rng.standard_normal((n, 2))
    elif kind == 1:
        ph = rng.uniform(0, np.pi / 4); be = rng.uniform(0, np.pi, n); E = np.c_[np.cos(ph) * np.cos(be), np.sin(ph) * np.sin(be)]
    else: E = rng.standard_normal((n, 2)) * np.exp(0.7 * rng.standard_normal((n, 1)))
    d, thmax = delta(E); E = E / d
    # Alice grid: uniform plus the CHSH-optimal directions
    al = np.r_[np.pi * (np.arange(KA) + rng.random()) / KA]
    k = kappa(E, al)
    if k > worst:
        worst = k; print(f"trial {t} kind {kind}: kappa/delta = {k:.9f}", flush=True)
        if k > 1 + 1e-7: print("  EXCEEDS: E =", E.tolist(), flush=True)
print(f"n={n}, Alice grid {KA}: {trials} trials, max kappa/delta = {worst:.9f} ({time.time()-t0:.0f}s)")
