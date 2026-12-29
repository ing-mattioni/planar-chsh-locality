# Does adding symmetric hexagons (three Bob directions: CHSH-complete) enlarge the Minkowski region?
import sys, numpy as np
from scipy.optimize import linprog
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
N = 360; th = np.pi * np.arange(N) / N
U = np.c_[np.cos(th), np.sin(th)]
A = np.abs(np.cos(th[:, None] - th[None, :]))
rng = np.random.default_rng(0)
def delta3(E):  # CHSH value for Alice on the full circle and three Bob vectors
    d = max(np.linalg.norm(E, axis=1))
    for j in range(3):
        for k in range(j + 1, 3):
            d = max(d, (np.linalg.norm(E[j] + E[k]) + np.linalg.norm(E[j] - E[k])) / 2)
    return d
def hexes(chi, n):
    a, b = np.cos(chi), np.sin(chi); out = []
    for _ in range(n):
        kind = rng.integers(3)
        if kind == 0: E = rng.standard_normal((3, 2))
        elif kind == 1:
            t = rng.uniform(0, np.pi, 3); sc = rng.uniform(0.3, 1.2, 3); E = np.c_[a * np.cos(t) * sc, b * np.sin(t) * sc]
        else:
            t = np.sort(rng.uniform(0, np.pi, 3)); E = np.c_[a * np.cos(t), b * np.sin(t)]
        E = E / delta3(E)
        out.append(np.max(np.abs(E @ U.T), axis=0))
    return np.array(out).T
for d in (10, 17.5, 25, 32.5, 40):
    chi = np.deg2rad(d); a, b = np.cos(chi), np.sin(chi)
    h = np.sqrt(a * a * np.cos(th) ** 2 + b * b * np.sin(th) ** 2)
    Hx = hexes(chi, 30000)
    base = np.c_[np.full(N, 1 / np.sqrt(2)), A]
    r0 = linprog(np.ones(base.shape[1]), A_ub=-base, b_ub=-h, bounds=(0, None), method="highs")
    full = np.c_[base, Hx]
    r1 = linprog(np.ones(full.shape[1]), A_ub=-full, b_ub=-h, bounds=(0, None), method="highs")
    wh = r1.x[1 + N:].sum()
    print(f"chi={d:5.1f}: tau without hexagons {r0.fun:.5f} (radius {1/r0.fun:.5f}); with hexagons {r1.fun:.5f} (radius {1/r1.fun:.5f}); hexagon weight {wh:.3f}", flush=True)
