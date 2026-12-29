# Isotropic case on the grid of N directions, rotation-covariant models with Bob patterns of 1 or 3 sign changes.
# Minimise the total weight (expect 1), then the weight of the 3-change patterns. Prints the gap triples used.
import sys, numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
N = int(sys.argv[1]); kappa = 1 / np.sqrt(2)
def base(gaps):
    y = np.ones(N); pos = 0; sgn = 1
    for g in gaps[:-1]:
        y[pos:pos + g] = sgn; pos += g; sgn = -sgn
    y[pos:] = sgn
    return y            # values on 0..N-1 ; antisymmetric extension
triples = [(g1, g2, N - g1 - g2) for g1 in range(1, N - 1) for g2 in range(1, N - g1) if g1 <= g2 and g1 <= N - g1 - g2]
classes = [(N,)] + triples
P = len(classes)
def ext(v):             # antisymmetric extension to Z_{2N}
    return np.r_[v, -v]
# variables: rho_g (P) and sigma_g(i), i=0..N-1 (P*N)
nv = P + P * N
Aeq = lil_matrix((N + 1, nv)); beq = np.zeros(N + 1)
for gi, g in enumerate(classes):
    y2 = ext(base(list(g)))
    for d in range(N):
        # (1/N) sum_{r=0}^{N-1} sigma(r + d) y(r) ; sigma antisymmetric
        for r in range(N):
            idx = (r + d) % (2 * N)
            sgn = 1 if idx < N else -1
            Aeq[d, P + gi * N + (idx % N)] += sgn * y2[r] / N
for d in range(N): beq[d] = kappa * np.cos(d * np.pi / N)
Aub = lil_matrix((2 * P * N, nv)); k = 0
for gi in range(P):
    for i in range(N):
        Aub[k, P + gi * N + i] = 1; Aub[k, gi] = -1; k += 1
        Aub[k, P + gi * N + i] = -1; Aub[k, gi] = -1; k += 1
bounds = [(0, None)] * P + [(None, None)] * (P * N)
c1 = np.r_[np.ones(P), np.zeros(P * N)]
r1 = linprog(c1, A_ub=Aub.tocsr(), b_ub=np.zeros(2 * P * N), A_eq=Aeq[:N].tocsr(), b_eq=beq[:N], bounds=bounds, method="highs")
print(f"N={N}: {P} classes; minimal total weight {r1.fun:.9f}")
Aeq[N, :P] = 1.0; beq[N] = 1.0
c2 = np.r_[0.0, np.ones(P - 1), np.zeros(P * N)]
r2 = linprog(c2, A_ub=Aub.tocsr(), b_ub=np.zeros(2 * P * N), A_eq=Aeq.tocsr(), b_eq=beq, bounds=bounds, method="highs")
print(f"   with total weight 1: minimal weight of 3-change patterns {r2.fun:.6f}  (continuum bound (pi/(2 sqrt 2) - 1)/2 = {(np.pi/(2*np.sqrt(2))-1)/2:.6f})")
rho = r2.x[:P]; sig = r2.x[P:].reshape(P, N)
for gi in np.argsort(-rho):
    if rho[gi] < 1e-7: break
    t = sig[gi] / rho[gi]
    print(f"   weight {rho[gi]:.5f} gaps {classes[gi]} | Alice: {' '.join('+' if x > 0.999 else '-' if x < -0.999 else f'{x:+.2f}' for x in t)}")
