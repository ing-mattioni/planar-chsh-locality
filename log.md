# Work log

All times 29 December 2026. Exploratory scripts are in `numerics/` (floating point; not part of the proof). Commands: `python <script> <args>`, with `numpy` and `scipy`.

## 1. Reformulation and first tests

- The question is the Hilbert–Schmidt inequality of Wu (Eq. (21)) for the plane: `|| sum M_ij a_i b_j^T ||_F <= ||M||`. For the CHSH matrix the two sides are equal for all unit vectors.
- `cg.py 6`: column generation on grids of 6 directions, several anisotropies and two offsets: local value at most 1.000000000 (equal to 1 when the optimal CHSH directions are on the grid).
- `cg2.py 9 1`: grids of 9 directions, shifted and random lists, phi = 22.5°, 17°, 33°: values between 0.9932 and 0.9994.
- `hunt.py 5 5 1 150` and `hunt.py 6 6 2 400`: hill climbing on all angles and on phi with c² + s² = 1: every start converges to 1.0000000000 and none exceeds it.

## 2. Attempts at a general proof (not successful)

- Convex-body form: with `K` the ellipse of semi-axes c, s and `kappa(K) = sup_M sum_i |sum_j M_ij e_j| / ||M||` (e_j in K), the claim is `kappa(K) = sqrt(c²+s²)`. `kappa` is sublinear for Minkowski sums and monotone. Unit segments have `kappa = 1`; the disc of radius 1/√2 has `kappa = 1` (Krivine); hexagons `conv{±v1,±v2,±v3}` have `kappa` equal to their CHSH value (three columns: only CHSH facets).
- `mink.py`: covering the ellipse by the disc plus a zonoid (linear programme): radius at least 0.9586 in the worst direction (25°); the closed form of Theorem A gives 0.9423. A dual certificate shows that this method cannot reach the circle (value at least 1.009 at 22.5°).
- `mink_hex.py`: adding hexagons: radius about 0.982 (random dictionary of 30000 hexagons). Exactness is impossible with Minkowski sums of these bodies.
- `crofton.py`: explicit model, Bob answers the side of a random line (Crofton measure on half of the ellipse), Alice optimal: visibility 0.963 (isotropic), 0.972 to 0.984 at 22.5°. Not exact.
- `tri_products.py`: cos θ/√2 is not a mixture of shifted triangle waves and products of three shifted triangle waves (minimal weight 1.61).
- Necessary structure of an exact model on the circle c² + s² = 1 (derived by hand): the tight CHSH inequalities split the settings into disjoint quadruples; with cos η(ε) = |X u_ε|, Bob's two answers in the quadruple agree with probability cos² η, and the free answer of Alice has bias −η'(ε). Pairs of square waves cannot give an exact model, even for c = s.

## 3. What worked

- `three_changes.py`: on grids of 8 and 12 directions the exact value 1 is reached with Bob's sign vectors restricted to at most three sign changes per half-turn (isotropic and phi = 30°); with one sign change the value is 1.0824.
- `min_three.py`: the least total weight of three-change vectors is 0.041 (N = 8) and 0.049 (N = 12) in the isotropic case; in the continuum the bound is (quarter perimeter − 1)/2 = 0.055.
- Grid lemma (Lemma 1 of the note): locality on the grid of N directions gives locality for all lists after a factor cos²(π/2N). This turns the grid computations into theorems for all angles.
- `alice_circle.py`: Alice on a fine grid of the whole circle, Bob with 3 to 6 arbitrary vectors normalised to CHSH value 1: local value at most 0.9999996 (never above 1). `rank2.py`: if Alice also has only the listed directions, CHSH on the lists is not enough (6×6 example, value 1.0008).
- `covariant.py`, `covariant2.py`: search for a closed-form family of models in the isotropic case. Rotation-covariant exact models exist on grids of 8, 16 and 24 directions (three-change weight 0.041, 0.052, 0.054); with Alice's reply to the square wave fixed to the clipped cosine an exact model still exists, with weight 0.107 to 0.119. No closed form was found, so the full statement stays open.

## 4. Certificates and verification

- Grid certificates, N = 64, 30 directions in steps of 1.5°: column generation with a purpose-written interior-point solver that uses the symmetries of the grid matrix (about 80 minutes on 10 processes), then reduction to vertex solutions to make the files smaller (about 60 minutes). Files 10 and 16 failed the exact check after the reduction and are kept unreduced.
- Optimum `W` of the linear programme (floating point): between 0.999925 (33°) and 1 (22.5° and 45°). On the grid the matrix is local slightly outside the unit circle, except where the grid contains a tight CHSH configuration.
- Certified radius 0.999316380. It is limited by cos²(π/128) = 0.999398 and by the 1.5° spacing (factor 0.999914). N = 96 would give about 0.9996 (not computed).
- `verify.py` was written by a sub-agent from the specification. The main session read it line by line and wrote `independent_check.py` separately (ball arithmetic); both accept the 30 certificates and give the same radius.
- Closed form: certified radius 0.942301450. From 16.5° on the best points lie on the tangent from Krivine's point to the curve `L(c,s) = 1`, so more directions would not help.
- Counterexample: found in floating point with `rank2.py`, then moved to Pythagorean points; the Bell functional is supported on 4 rows and 4 columns.
- Not in the package: certificates for the hexagon method of Section 2 (with Krivine's disc; certified radius 0.987), superseded by the grid certificates.
- Literature check on 29 December 2026: the papers of Acín, Gisin, Toner and of Hirsch et al. settle the case c = s only; nothing found for c ≠ s beyond Wu's paper.
