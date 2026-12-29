# Among exact models (total weight 1) with Bob patterns of at most 3 sign changes per half-turn,
# minimise the weight of the 3-change patterns. Grid of n directions for both parties.
import sys, itertools, numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix, hstack, vstack, identity
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
phideg = float(sys.argv[1]); n = int(sys.argv[2]); off = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
phi = np.deg2rad(phideg); c, s = np.cos(phi), np.sin(phi)
be = np.pi * np.arange(n) / n; al = np.pi * (np.arange(n) + off) / n
C = c * np.outer(np.cos(al), np.cos(be)) + s * np.outer(np.sin(al), np.sin(be))
pats = []; info = []
for k in (1, 3):
    for pos in itertools.combinations(range(n), k):
        y = np.ones(n); cur = 1
        for j in range(n):
            if j in pos and j > 0: cur = -cur
            y[j] = cur
        wrap = (y[-1] == y[0])
        if (0 in pos) != wrap: continue
        pats.append(y); info.append(pos)
Y = np.array(pats); P = len(Y); m = n
is3 = np.array([len(p) == 3 for p in info], dtype=float)
nv = P + m * P
Aeq = lil_matrix((m * n + 1, nv))
for i in range(m):
    for j in range(n):
        Aeq[i * n + j, P + i * P: P + (i + 1) * P] = Y[:, j]
Aeq[m * n, :P] = 1.0
beq = np.r_[C.ravel(), 1.0]
I = identity(P, format="csr"); rows = []
for i in range(m):
    mid = [csr_matrix((P, P))] * m
    a = list(mid); a[i] = I; b = list(mid); b[i] = -I
    rows.append(hstack([-I] + a)); rows.append(hstack([-I] + b))
Aub = vstack(rows).tocsr()
res = linprog(np.r_[is3, np.zeros(m * P)], A_ub=Aub, b_ub=np.zeros(Aub.shape[0]), A_eq=Aeq.tocsr(), b_eq=beq,
              bounds=[(0, None)] * P + [(None, None)] * (m * P), method="highs")
print(f"phi={phideg} n={n} offset={off}: status {res.status}, minimal weight of 3-change patterns {res.fun:.6f}")
# polygon quarter perimeter prediction
Ev = np.c_[c * np.cos(be), s * np.sin(be)]; Ev2 = np.vstack([Ev, -Ev[0]])
per4 = np.sum(np.linalg.norm(np.diff(Ev2, axis=0), axis=1)) / 2
print(f"   (quarter perimeter of the polygon - 1)/2 = {(per4 - 1) / 2:.6f}")
pi = res.x[:P]; tau = res.x[P:].reshape(m, P)
print("   1-change weights by position:", np.round([pi[k] for k in range(P) if len(info[k]) == 1], 5).tolist())
for k in np.argsort(-pi):
    if pi[k] < 1e-8: break
    if len(info[k]) == 3:
        g = tuple(int(x) for x in np.diff(list(info[k]) + [info[k][0] + n]))
        t = tau[:, k] / pi[k]
        print(f"   {pi[k]:.5f} changes {info[k]} gaps {g} | Alice response: {' '.join(f'{x:+.2f}' for x in t)}")
