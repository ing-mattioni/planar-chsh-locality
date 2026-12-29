# Isotropic covariant model on the grid of N directions with the response to the square wave FIXED to the
# clipped cosine clip(sqrt2 cos(phi)).  Is an exact model (total weight 1) still possible?  Which 3-change
# patterns are needed, and with what total weight?
import sys, numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
N = int(sys.argv[1]); mode = sys.argv[2] if len(sys.argv) > 2 else "fix"
kappa = 1 / np.sqrt(2)
def base(gaps):
    y = np.ones(N); pos = 0; sgn = 1
    for g in gaps[:-1]:
        y[pos:pos + g] = sgn; pos += g; sgn = -sgn
    y[pos:] = sgn
    return y
triples = [(g1, g2, N - g1 - g2) for g1 in range(1, N - 1) for g2 in range(1, N - g1) if N - g1 - g2 >= 1]
classes = [(N,)] + triples; P = len(classes)
nv = P + P * N
Aeq = lil_matrix((N + 1 + N, nv)); beq = np.zeros(N + 1 + N)
for gi, g in enumerate(classes):
    y2 = np.r_[base(list(g)), -base(list(g))]
    for d in range(N):
        for r in range(N):
            idx = (r + d) % (2 * N); sgn = 1 if idx < N else -1
            Aeq[d, P + gi * N + (idx % N)] += sgn * y2[r] / N
for d in range(N): beq[d] = kappa * np.cos(d * np.pi / N)
Aeq[N, :P] = 1.0; beq[N] = 1.0
nrows = N + 1
if mode == "fix":
    phi = (np.arange(N) - (N - 1) / 2) * np.pi / N
    tau1 = np.clip(np.sqrt(2) * np.cos(phi), -1, 1)
    for i in range(N):
        Aeq[N + 1 + i, P + i] = 1.0; Aeq[N + 1 + i, 0] = -tau1[i]   # sigma_1(i) = rho_1 * tau1(i)
    nrows = N + 1 + N
Aub = lil_matrix((2 * P * N, nv)); k = 0
for gi in range(P):
    for i in range(N):
        Aub[k, P + gi * N + i] = 1; Aub[k, gi] = -1; k += 1
        Aub[k, P + gi * N + i] = -1; Aub[k, gi] = -1; k += 1
bounds = [(0, None)] * P + [(None, None)] * (P * N)
c2 = np.r_[0.0, np.ones(P - 1), np.zeros(P * N)]
r2 = linprog(c2, A_ub=Aub.tocsr(), b_ub=np.zeros(2 * P * N), A_eq=Aeq[:nrows].tocsr(), b_eq=beq[:nrows], bounds=bounds, method="highs")
print(f"N={N} mode={mode}: status {r2.status} ({r2.message[:40]}); minimal 3-change weight {r2.fun if r2.status == 0 else float('nan'):.6f}")
if r2.status == 0:
    rho = r2.x[:P]; sig = r2.x[P:].reshape(P, N)
    for gi in np.argsort(-rho)[:14]:
        if rho[gi] < 1e-7: break
        t = sig[gi] / rho[gi]
        print(f"   weight {rho[gi]:.5f} gaps {classes[gi]} | Alice: {' '.join('+' if x > 0.999 else '-' if x < -0.999 else f'{x:+.2f}' for x in t)}")
