These programmes are floating-point explorations: evidence and failed attempts, not proofs.

Run them from this folder with `python <script> <arguments>`, with `numpy` and `scipy` installed. All results are printed; the only files written are the `.npy` files named in the table, in the current folder. `log.md` says which runs were made and what they gave.

Notation: `E = c cos(alpha) cos(beta) + s sin(alpha) sin(beta)`, `(c, s) = (cos phi, sin phi)` on the unit circle. The local value of a matrix is the least total weight of a decomposition into sign matrices `u v^T`; the matrix is local if and only if it is at most 1.

| File | Purpose | Arguments | Output |
|---|---|---|---|
| `cg.py` | local value of `E` on grids of K directions, aligned and shifted by half a step, by column generation | K | screen |
| `cg2.py` | the same on aligned, shifted and random lists (imports `cg.py`) | K, seed (default 0) | screen |
| `hunt.py` | search for a violation: hill climbing over all angles and `phi` | m, n, seed, seconds | screen |
| `rank2.py` | random rank-2 matrices scaled to satisfy every CHSH inequality on the lists: are they local? | size, trials, seed (default 0) | screen, `counter_*.npy` when the value exceeds 1 |
| `structure.py` | strategies used by an optimal local model on the grid of K directions | K, phi in degrees | screen, `model_*.npy` |
| `mink.py` | locality region from Krivine's disc plus a zonoid (linear programme), compared with the closed form and the octagon | none | table on screen |
| `mink_hex.py` | the same with random symmetric hexagons added (three directions for Bob) | none | screen |
| `alice_circle.py` | Alice on a fine grid of the circle, Bob with n arbitrary planar vectors: local value divided by CHSH value | n, trials, size of Alice's grid, seed (default 0) | screen |
| `crofton.py` | explicit model "random line across half of the ellipse", best reply of Alice: visibility reached | phi in degrees, direction of the cut in degrees, n, scale (default 1) | screen |
| `three_changes.py` | local value with Bob's sign vectors restricted to at most k sign changes per half-turn | phi in degrees, n, k, any fourth argument prints the weights | screen |
| `min_three.py` | least total weight of the three-change vectors in an exact model on a grid | phi in degrees, n, offset of Alice's grid in steps (default 0) | screen |
| `tri_products.py` | is a multiple of the cosine a mixture of shifted triangle waves and products of three of them? | size of the angle grid, half the number of shifts, multiple (default 1/√2) | screen |
| `covariant.py` | isotropic case, rotation-covariant exact models on the grid of N directions: least weight of the three-change vectors | N | screen |
| `covariant2.py` | the same with Alice's reply to the square wave fixed to the clipped cosine | N, mode (default `fix`; any other word leaves the reply free) | screen |
| `boundary_checks.py` | checks for `boundary_structure.md`: closed form of the mean index, random pairs obeying the rule, the two rectangle constructions | none | screen (saved as `boundary_checks_output.txt`) |
