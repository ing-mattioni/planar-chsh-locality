# Generator of the closed-form certificates (floating point; checked rigorously by verify.py).
# For each direction chi: the largest rho such that some 0 <= r <= rho sin(chi) satisfies
#   sqrt(2) r + L(rho cos(chi) - r, rho sin(chi) - r) <= 1 - 1e-6,
# where L(p, q) is a quarter of the perimeter of the ellipse with semi-axes p, q.
import json
import os
import sys
from fractions import Fraction as Fr
from math import cos, floor, pi, sin, sqrt
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ellipe

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
DEN = 10 ** 9
STEP, COUNT = 1.5, 29                       # directions 1.5, 3, ..., 43.5 degrees


def quarter(p, q):
    return p * ellipe(1 - (q / p) ** 2)


def best(rho, chi):
    c, s = rho * cos(chi), rho * sin(chi)
    f = lambda r: sqrt(2) * r + quarter(c - r, s - r)
    res = minimize_scalar(f, bounds=(0, s), method="bounded", options={"xatol": 1e-12})
    return min((res.fun, res.x), (f(0.0), 0.0))


out = []
for t in range(1, COUNT + 1):
    chi = STEP * t * pi / 180
    rho = brentq(lambda z: best(z, chi)[0] - (1 - 1e-6), 0.5, 1.2, xtol=1e-13)
    r = best(rho, chi)[1]
    c, s, r = (Fr(floor(x * DEN), DEN) for x in (rho * cos(chi), rho * sin(chi), r))
    out.append({"c": str(c), "s": str(s), "r": str(r)})
    print(f"chi {STEP * t:5.1f}  rho {rho:.6f}  r {float(r):.6f}")
with open(os.path.join(HERE, "..", "certificates", "closed_form.json"), "w", encoding="utf-8", newline="\n") as f:
    json.dump(out, f, indent=1)
