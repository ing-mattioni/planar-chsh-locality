# Optimal local model on a uniform grid of K directions (both parties), kernel
# C = c cos a cos b + s sin a sin b on the unit circle c^2+s^2=1. Prints the strategies used.
import sys, itertools, time
import numpy as np
from scipy.optimize import linprog
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
K = int(sys.argv[1]); phideg = float(sys.argv[2])
phi = np.deg2rad(phideg); c, s = np.cos(phi), np.sin(phi)
al = np.pi * np.arange(K) / K; be = al.copy()
C = c * np.outer(np.cos(al), np.cos(be)) + s * np.outer(np.sin(al), np.sin(be))
U = np.array([[1] + list(t) for t in itertools.product([1, -1], repeat=K - 1)], dtype=float)
def oracle(M):
    T = U @ M; vals = np.abs(T).sum(axis=1); k = int(np.argmax(vals))
    v = np.sign(T[k]); v[v == 0] = 1
    return vals[k], U[k].copy(), v
rng = np.random.default_rng(0); cols = []; keys = set()
def add(u, v):
    key = tuple(np.outer(u, v).ravel().astype(int))
    if key not in keys: keys.add(key); cols.append(np.array(key, dtype=float)); 
for _ in range(400):
    _, u, v = oracle(rng.standard_normal((K, K))); add(u, v); add(u, -v)
# square-wave pairs as warm start
for i in range(2 * K):
    for j in range(2 * K):
        u = np.sign(np.cos(al - (i + 0.5) * np.pi / K)); v = np.sign(np.cos(be - (j + 0.5) * np.pi / K)); add(u, v)
t0 = time.time()
for it in range(6000):
    A = np.array(cols).T
    res = linprog(np.ones(A.shape[1]), A_eq=A, b_eq=C.ravel(), bounds=(0, None), method="highs")
    y = res.eqlin.marginals.reshape(K, K)
    best, u, v = oracle(y)
    if it % 50 == 0: print(f"it {it} value {res.fun:.8f} oracle {best:.6f} cols {len(cols)} t {time.time()-t0:.0f}s", flush=True)
    if best <= 1 + 1e-8: break
    add(u, v); b2, u2, v2 = oracle(-y); add(u2, -v2)
print(f"FINAL K={K} phi={phideg}: value {res.fun:.9f} after {it} iterations, {time.time()-t0:.0f}s")
w = res.x; idx = np.argsort(-w)
def changes(p):   # sign changes per half turn, using antisymmetry
    ext = np.r_[p, -p[0]]; return int(np.sum(ext[1:] != ext[:-1]))
stats = {}
print("weight | Alice pattern | Bob pattern | sign changes (A,B)")
for k in idx[:60]:
    if w[k] < 1e-9: break
    Mx = cols[k].reshape(K, K); u = Mx[:, 0] * Mx[0, 0]; v = Mx[0, :]  # u v^T with u_0 = +1 convention
    u = Mx[:, 0] / Mx[0, 0] ; v = Mx[0, :]
    print(f"{w[k]:.5f} | {''.join('+' if t > 0 else '-' for t in u)} | {''.join('+' if t > 0 else '-' for t in v)} | {changes(u)},{changes(v)}")
tot = {}
for k in range(len(w)):
    if w[k] > 1e-9:
        Mx = cols[k].reshape(K, K); u = Mx[:, 0] / Mx[0, 0]; v = Mx[0, :]
        key = (changes(u), changes(v)); tot[key] = tot.get(key, 0) + w[k]
print("total weight by sign-change counts (Alice,Bob):", {k: round(v, 5) for k, v in sorted(tot.items())})
np.save(f"model_K{K}_phi{phideg}.npy", {"w": w, "cols": np.array(cols)}, allow_pickle=True)
