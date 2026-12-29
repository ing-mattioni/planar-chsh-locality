# Test of an explicit model. Bob's settings: e(beta) = X u_beta with beta in a half-circle around omega.
# Hidden variable: a random line (Crofton measure dp dtheta / 4) meeting the half-body; Bob answers the side.
# Left-over probability: Bob answers +1 on the whole half-plane. Alice: best response (LP per direction).
# Output: the visibility v(a) such that v(a) * a.e is reproduced; the model works if min v >= 1.
import sys, numpy as np
from scipy.optimize import linprog
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
phideg = float(sys.argv[1]); omdeg = float(sys.argv[2]); n = int(sys.argv[3]); scale = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
phi = np.deg2rad(phideg); om = np.deg2rad(omdeg)
c, s = scale * np.cos(phi), scale * np.sin(phi)
beta = om - np.pi / 2 + np.pi * (np.arange(n) + 0.5) / n
E = np.c_[c * np.cos(beta), s * np.sin(beta)]            # Bob vectors (representatives in the half-plane)
NT, NP = 2400, 2400
pats = {}
th = np.pi * (np.arange(NT) + 0.5) / NT
for t in th:
    nvec = np.array([np.cos(t), np.sin(t)])
    proj = E @ nvec
    lo, hi = proj.min(), proj.max()
    p = lo + (hi - lo) * (np.arange(NP) + 0.5) / NP
    w = (hi - lo) / NP * (np.pi / NT) / 4.0
    S = np.sign(proj[None, :] - p[:, None]).astype(np.int8)   # NP x n
    # group identical rows
    keys, counts = np.unique(S, axis=0, return_counts=True)
    for k, cnt in zip(keys, counts):
        kk = tuple(k)
        if kk[0] < 0: kk = tuple(-x for x in kk)   # global sign is absorbed by Alice's response
        pats[kk] = pats.get(kk, 0.0) + cnt * w
tot = sum(pats.values())
allplus = tuple([1] * n)
print(f"phi={phideg} omega={omdeg} n={n} scale={scale}: line mass {tot:.5f} (quarter perimeter of the sampled half-body), patterns {len(pats)}")
pats[allplus] = pats.get(allplus, 0.0) + max(0.0, 1.0 - tot)
Y = np.array(list(pats.keys()), dtype=float); pi = np.array(list(pats.values()))
P = len(pi)
vmin = 9; worst = None
for adeg in np.arange(0, 180, 3.0):
    a = np.array([np.cos(np.deg2rad(adeg)), np.sin(np.deg2rad(adeg))])
    target = E @ a
    # maximise v : sum_y pi_y t_y Y[y,j] - v*target_j = 0, |t_y| <= 1
    cvec = np.r_[np.zeros(P), -1.0]
    Aeq = np.c_[(Y * pi[:, None]).T, -target]
    res = linprog(cvec, A_eq=Aeq, b_eq=np.zeros(n), bounds=[(-1, 1)] * P + [(0, None)], method="highs")
    v = res.x[-1]
    if v < vmin: vmin, worst = v, adeg
print(f"   min over Alice directions of the visibility: {vmin:.6f} (at {worst} deg)")
