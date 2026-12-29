# Column generation: is C_ij = c cos(a_i)cos(b_j) + s sin(a_i)sin(b_j) in conv{u v^T}?
# min sum w  s.t.  sum_k w_k u_k v_k^T = C, w >= 0.  Value > 1  <=>  nonlocal.
import sys, itertools, time
import numpy as np
from scipy.optimize import linprog
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

def all_signs(m):
    # sign vectors with first entry +1
    return np.array([[1] + list(t) for t in itertools.product([1, -1], repeat=m - 1)], dtype=float)

def oracle(M, U):
    T = U @ M                      # rows: u^T M
    vals = np.abs(T).sum(axis=1)
    k = int(np.argmax(vals))
    return vals[k], U[k], np.sign(T[k]) + (T[k] == 0)

def local_value(C, U, tol=1e-9, maxit=4000, verbose=False):
    m, n = C.shape
    cols = []
    rng = np.random.default_rng(1)
    # start: columns from rounding C itself and random M
    for _ in range(5):
        M0 = C + 0.3 * rng.standard_normal(C.shape)
        _, u, v = oracle(M0, U); cols.append(np.outer(u, v).ravel())
        cols.append(-np.outer(u, v).ravel())
    for i in range(m):
        for j in range(n):
            e = np.zeros((m, n)); e[i, j] = 1
            _, u, v = oracle(e + 1e-3 * rng.standard_normal((m, n)), U)
            cols.append(np.outer(u, v).ravel()); cols.append(-np.outer(u, v).ravel())
    val = None
    for it in range(maxit):
        A = np.array(cols).T
        res = linprog(np.ones(A.shape[1]), A_eq=A, b_eq=C.ravel(), bounds=(0, None), method="highs")
        if res.status != 0:
            # infeasible restricted problem: add more random columns
            for _ in range(50):
                _, u, v = oracle(rng.standard_normal((m, n)), U)
                cols.append(np.outer(u, v).ravel()); cols.append(-np.outer(u, v).ravel())
            continue
        y = res.eqlin.marginals.reshape(m, n)   # dual: maximise <y,C> s.t. u^T y v <= 1
        best, u, v = oracle(y, U)
        val = res.fun
        if verbose: print(it, val, best, len(cols))
        if best <= 1 + tol:
            return val, y, it
        cols.append(np.outer(u, v).ravel())
        _, u2, v2 = oracle(-y, U); cols.append(-np.outer(u2, v2).ravel())
    return val, y, -1

if __name__ == "__main__":
    K = int(sys.argv[1])
    U = all_signs(K)
    al = np.pi * np.arange(K) / K
    for off in (0.0, 0.5):
        be = np.pi * (np.arange(K) + off) / K
        for phideg in (0, 10, 15, 22.5, 30, 40, 45):
            phi = np.deg2rad(phideg); c, s = np.cos(phi), np.sin(phi)
            C = c * np.outer(np.cos(al), np.cos(be)) + s * np.outer(np.sin(al), np.sin(be))
            t0 = time.time(); val, y, it = local_value(C, U)
            print(f"K={K} offset={off} phi={phideg:5.1f}: local value {val:.9f}  (iters {it}, {time.time()-t0:.1f}s)", flush=True)
