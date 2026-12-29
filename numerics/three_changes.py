# Is the kernel a^T X b reproduced with Bob's deterministic patterns restricted to at most kmax sign changes
# per half-turn?  Grid of n directions for both parties.  Value 1 means yes (on this grid).
import sys, itertools, numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix, hstack, vstack, identity
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
phideg = float(sys.argv[1]); n = int(sys.argv[2]); kmax = int(sys.argv[3]); dump = len(sys.argv) > 4
phi = np.deg2rad(phideg); c, s = np.cos(phi), np.sin(phi)
al = np.pi * np.arange(n) / n; be = al.copy()
C = c * np.outer(np.cos(al), np.cos(be)) + s * np.outer(np.sin(al), np.sin(be))
pats = []; info = []
for k in range(1, kmax + 1, 2):
    for pos in itertools.combinations(range(n), k):   # sign change just before index pos (pos=0: at the wrap)
        y = np.ones(n); sgn = 1
        cur = 1
        for j in range(n):
            if j in pos and j > 0: cur = -cur
            y[j] = cur
        # change "at 0" means y_0 = -(-y_{n-1})... with antisymmetry the wrap change is present iff y_{n-1} == y_0
        wrap = (y[-1] == y[0])
        if (0 in pos) != wrap: continue
        pats.append(y); info.append(pos)
Y = np.array(pats); P = len(Y); m = n
print(f"phi={phideg} n={n} kmax={kmax}: {P} Bob patterns")
nv = P + m * P
cvec = np.r_[np.ones(P), np.zeros(m * P)]
Aeq = lil_matrix((m * n, nv))
for i in range(m):
    for j in range(n):
        Aeq[i * n + j, P + i * P: P + (i + 1) * P] = Y[:, j]
I = identity(P, format="csr")
blocks_pos = []; blocks_neg = []
rows = []
for i in range(m):
    left = -I
    mid = [csr_matrix((P, P))] * m
    mid_pos = list(mid); mid_pos[i] = I
    mid_neg = list(mid); mid_neg[i] = -I
    rows.append(hstack([left] + mid_pos)); rows.append(hstack([left] + mid_neg))
Aub = vstack(rows).tocsr()
res = linprog(cvec, A_ub=Aub, b_ub=np.zeros(Aub.shape[0]), A_eq=Aeq.tocsr(), b_eq=C.ravel(),
              bounds=[(0, None)] * P + [(None, None)] * (m * P), method="highs")
print(f"   value {res.fun:.9f}")
if dump:
    pi = res.x[:P]; order = np.argsort(-pi)
    w1 = sum(pi[k] for k in range(P) if len(info[k]) == 1); w3 = sum(pi[k] for k in range(P) if len(info[k]) == 3)
    print(f"   weight on 1-change {w1:.5f}, on 3-change {w3:.5f}")
    for k in order[:40]:
        if pi[k] < 1e-9: break
        print(f"   {pi[k]:.5f} changes at {info[k]}  gaps {tuple(np.diff(list(info[k]) + [info[k][0] + n]))}")
