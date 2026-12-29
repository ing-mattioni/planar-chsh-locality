# Specification of the certificates and of the checks

Notation as in `proof.md`. `Loc` is the set of pairs `(c, s)` for which `E_ij = c cos(a_i) cos(b_j) + s sin(a_i) sin(b_j)` is local for all finite angle lists. No floating-point number enters an accept/reject decision of `code/verify.py`.

## Hull rule (used twice)

If the points `P_0 = (1,0), P_1, ..., P_T` are in `Loc`, sorted by increasing polar angle, with `0 <= s <= c`, the last one on the diagonal `c = s` and consecutive angles less than 10° apart, then every `(c,s)` with `c² + s² <= rho²` is in `Loc`, where `rho = min_t dist(0, line through P_t and P_{t+1})` and `dist² = (P_t × P_{t+1})² / |P_{t+1} - P_t|²`. The program checks order and gaps with exact cross and dot products (`176/1000 < tan 10°` is checked), computes `rho²` exactly and prints a decimal lower bound of `rho`.

## D. Grid certificates (Theorem B)

Files `certificates/grid_N<N>_<index>.json`, one for each direction `1.5°, 3°, ..., 45°`:

- `N`: number of grid directions `k π/N`, `k = 0..N-1`;
- `c`, `s`: the rational pair, as strings `"p/q"`; in the last file `c = s`;
- `den`: common denominator of the weights;
- `bob`: list of `{y, p, t}`. `y` is a sign vector, coded as `[first sign, p1, p2, ...]`: the sign changes between positions `p-1` and `p`, `0 < p1 < p2 < ... < N`. `p` is an integer, the weight `p_y` in units of `1/den`. `t` is a list of `[w, code]`: the response vector is `t_y = sum w · (sign vector of code)`, integers in units of `1/den`.

Checks:

- D1. `p_y >= 0` and `|t_y,i| <= p_y` for all `i`, on the rebuilt `t_y`; `C'' = sum_y t_y y^T`, exact integers. (The sum is done on packed integers; on the first certificate it is compared with the entry-by-entry sum.)
- D2. Enclosures of `cos(kπ/N)`, `sin(kπ/N)`: `π` from Machin's formula with alternating-series bounds; cosine from consecutive partial sums of its series; rounded to rationals with error at most `10^-30`. From them an upper bound `S` of `sum_kl |G_kl(c,s) - C''_kl|`. Accept iff `sum_y p_y + S <= 1`.
- D3. `COS2_LOW`: a rational lower bound of `cos²(π/(2N))`. Certified points `P_t = COS2_LOW · (c, s)`.
- D4. Hull rule on `(1,0)` and the points `P_t`. Krivine's point is not used.
- D5. Controls that must be rejected: target multiplied by `1.001`; all weights multiplied by `0.999`, with `t_y` clipped and not clipped.

`code/independent_check.py` repeats D1–D4 with other means: `t_y` built term by term, `C''` as a 64-bit integer matrix product (with a bound that excludes overflow), cosines and the final inequality in Arb ball arithmetic.

## B. Closed-form points (Theorem A)

`certificates/closed_form.json`: list of `{c, s, r}`. Checks:

- B5. `0 <= r <= s <= c`, `r < c`, and the upper end of a ball enclosure of `sqrt(2) r + L(c-r, s-r)` is `<= 1`. `L` is computed twice: as `(c-r) E(1 - ((s-r)/(c-r))²)` with the complete elliptic integral of the second kind, and by rigorous integration of its definition; both must satisfy the inequality and the two enclosures must overlap.
- B6. Krivine's point `(7071/10000, 7071/10000)`: `2 · 7071² <= 10000²`. Hull rule on `(1,0)`, the points of the file and Krivine's point.

## C. CHSH on the lists is not enough

`certificates/counterexample.json`: rational unit vectors `a_i`, `b_j` (six each), rationals `c >= s > 0`, an integer matrix `M`. With `C_ij = c a_i1 b_j1 + s a_i2 b_j2` the program checks exactly:

- every vector has norm 1; `|C_ij| <= 1`;
- for all rows `i ≠ i'` and columns `j ≠ j'`: `|C_ij + C_ij'| + |C_i'j - C_i'j'| <= 2` and `|C_ij - C_ij'| + |C_i'j + C_i'j'| <= 2`;
- `sum_ij M_ij C_ij > max_x sum_j |sum_i M_ij x_i|` over all `x` in `{±1}^6`;
- `c² + s² > 1`.

## Generators (not part of the proof)

`code/gridlp.py`, `code/make_*.py`, `code/compress_grid_certificates.py`, floating point. Grid: column generation for `min sum w` subject to `sum w_k u_k v_k^T = G(cos φ, sin φ)`, `w >= 0`; Bob's vectors are priced among patterns with at most three sign changes, plus the best reply to each Alice vector; the optimum `W` gives the target `((1 - margin)/W)(cos φ, sin φ)` with margin `2·10^-7`, rounded to rationals; the solution is rounded to multiples of `10^-13` and then reduced to a vertex solution to make the file smaller (two files, 10 and 16, are kept unreduced). The files were produced in more than one run. Closed form: largest `rho` and `r` with margin `10^-6`. Counterexample: search in floating point, then Pythagorean points and an integer `M`.

## Output

`check_output.txt`: one line per check (`PASS`/`FAIL`), the certified radii, last line `RESULT: ALL PASS` or `RESULT: FAIL`.
