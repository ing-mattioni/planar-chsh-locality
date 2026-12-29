# Is cos(theta)/sqrt(2) a convex combination of shifted triangle waves tri(theta-d) and of products
# tri(theta-d1) tri(theta-d2) tri(theta-d3)?  (tri = correlation of two square waves.)
import sys, itertools, numpy as np
from scipy.optimize import linprog
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
def tri(x):
    x = np.mod(x + np.pi, 2 * np.pi) - np.pi
    return 1 - 2 * np.abs(x) / np.pi
NT = int(sys.argv[1]); ND = int(sys.argv[2]); kappa = float(sys.argv[3]) if len(sys.argv) > 3 else 1 / np.sqrt(2)
th = np.pi * np.arange(NT) / NT                       # theta in [0, pi) (antisymmetry covers the rest)
d = np.pi * np.arange(-ND, ND) / (2 * ND) * 2         # shifts in [-pi, pi)
d = 2 * np.pi * np.arange(2 * ND) / (2 * ND) - np.pi
cols = []; lab = []
T = np.array([tri(th - x) for x in d])                # (2ND, NT)
for i in range(len(d)):
    cols.append(T[i]); lab.append((d[i],))
for i, j, k in itertools.combinations_with_replacement(range(len(d)), 3):
    cols.append(T[i] * T[j] * T[k]); lab.append((d[i], d[j], d[k]))
A = np.array(cols).T
target = kappa * np.cos(th)
# minimise total weight (signs allowed through the shift by pi: tri(theta - d - pi) = -tri(theta - d))
res = linprog(np.ones(A.shape[1]), A_eq=A, b_eq=target, bounds=(0, None), method="highs")
print(f"theta grid {NT}, shift grid {2*ND}, target {kappa:.6f} cos: status {res.status}, minimal total weight {res.fun:.9f}")
w = res.x
w1 = sum(w[i] for i in range(len(lab)) if len(lab[i]) == 1)
print(f"   weight on single triangles {w1:.6f}, on triple products {w.sum() - w1:.6f}")
for i in np.argsort(-w)[:25]:
    if w[i] < 1e-7: break
    print("   %.5f  shifts (deg): %s" % (w[i], " ".join(f"{np.rad2deg(x):7.1f}" for x in lab[i])))
