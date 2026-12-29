# tau(chi) = min { lam0 + |nu| : lam0/sqrt2 + (nu * |cos|)(theta) >= h(theta) for all theta },
# h(theta) = sqrt(cos^2 chi cos^2 theta + sin^2 chi sin^2 theta)  (ellipse with semi-axes cos chi, sin chi).
# The diagonal matrix diag(c,s) is local whenever tau(c,s) <= 1 (Krivine disc + zonoid argument).
import sys, numpy as np
from scipy.optimize import linprog
from scipy.special import ellipe
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
N = 720
th = np.pi * np.arange(N) / N          # theta grid on [0, pi)
A = np.abs(np.cos(th[:, None] - th[None, :]))   # |cos(theta_l - t_k)|
def tau(chi):
    a, b = np.cos(chi), np.sin(chi)
    h = np.sqrt(a * a * np.cos(th) ** 2 + b * b * np.sin(th) ** 2)
    c = np.r_[1.0, np.ones(N)]
    Aub = -np.c_[np.full(N, 1 / np.sqrt(2)), A]
    res = linprog(c, A_ub=Aub, b_ub=-h, bounds=(0, None), method="highs")
    return res.fun, res.x
def simple(chi):   # disc + smaller ellipse family
    a, b = np.cos(chi), np.sin(chi); best = 9
    for r in np.linspace(0, b, 400):
        A1, B1 = a - r, b - r
        if A1 <= 0: continue
        e2 = 1 - (B1 / A1) ** 2
        per = 4 * A1 * ellipe(e2)
        best = min(best, np.sqrt(2) * r + per / 4)
    return best
print("chi(deg)  tau_LP   radius=1/tau   simple-family  octagon  steering(per/4)")
for d in (0, 2.5, 5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25, 27.5, 30, 35, 40, 45):
    chi = np.deg2rad(d); t, x = tau(chi)
    a, b = np.cos(chi), np.sin(chi)
    octa = a + (np.sqrt(2) - 1) * b
    per4 = a * ellipe(1 - (b / a) ** 2)
    print(f"{d:5.1f}   {t:.5f}   {1/t:.5f}     {simple(chi):.5f}      {octa:.5f}  {per4:.5f}   lam0={x[0]:.4f}")
