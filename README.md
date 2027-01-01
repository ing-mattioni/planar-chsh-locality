# Planar CHSH and Bell locality with unequal strengths: partial result

Question proposed to Physics Commons in [issue 13201](https://github.com/OpenRSI-Foundation/physics-commons/issues/13201) (proposal by Xiaotian Li), accepted as problem [PC-91359](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91359). This partial result was submitted as [issue 14888](https://github.com/OpenRSI-Foundation/physics-commons/issues/14888) and accepted on 30 December 2026 (status: AI-checked). It comes from S. Wu, arXiv:2611.24604, Proposition 2(v) and Section VIII:

> For $c^2+s^2\le1$, is $E_{ij}=c\cos\alpha_i\cos\beta_j+s\sin\alpha_i\sin\beta_j$ Bell-local for all finite lists of angles $(\alpha_i)$, $(\beta_j)$?

$E$ is the correlation matrix of planar projective measurements on a two-qubit state with unbiased marginals, and $c^2+s^2\le1$ says that no choice of directions violates a CHSH inequality.

## Result

Let $\mathrm{Loc}$ be the set of pairs $(c,s)$ for which $E$ is local for all lists. It lies in the unit disc, and the question is whether it is the whole disc. Known before (Wu): $\mathrm{Loc}$ contains an octagon whose inscribed circle has radius $\cos(\pi/8)\approx0.9239$.

1. **$\mathrm{Loc}$ contains the disc of radius $0.99931$** (Theorem B). Computer-assisted, exact arithmetic; Krivine's theorem $K_G(2)=\sqrt2$ is not used.
2. **Closed form, by hand** (Theorem A): $(c,s)\in\mathrm{Loc}$ if $0\le r\le s\le c$ and $\sqrt2\,r+L(c-r,s-r)\le1$, where $L(p,q)$ is a quarter of the perimeter of the ellipse with semi-axes $p,q$. The hidden-variable model is explicit. This gives the disc of radius $0.9423$.
3. **Grid lemma** (standard shrinking-factor construction, as in Hirsch et al., arXiv:1609.06114; not new): if the matrix on the $N$ directions $k\pi/N$ is local at $(c,s)$, then $\cos^2(\pi/2N)\,(c,s)\in\mathrm{Loc}$. So the question is a limit of finite linear programmes.
4. **CHSH on the given lists is not enough**: an exact $4\times4$ example with $c^2+s^2>1$ in which every CHSH inequality on the lists holds and the matrix is not local.

**Not proved:** the ring $0.99931<\sqrt{c^2+s^2}\le1$, that is, the question itself. [`proof.md`](proof.md) has statements, proofs and the numerical evidence for the full statement.

Since then, locality on the unit circle was proved for $\min(|c|,|s|)\ge0.173\max(|c|,|s|)$ in [issue 16065](https://github.com/OpenRSI-Foundation/physics-commons/issues/16065) (Y. Sultan Abylkairov). What remains open is the part of the ring near the four axis points.

## Addendum, 1 January 2027: structure of local models on the boundary

[`boundary_structure.md`](boundary_structure.md) proves, for $c^2+s^2=1$ and in the parametrization of issue 16065, conditions that every (regular) local model must satisfy. No new region of locality is claimed.

1. **Rule.** Alice's function equals Bob's wherever Bob's function takes the same value at the parameters $t$ and $t-90^\circ$, and is free elsewhere.
2. **Jump bound** (any $(c,s)$). Bob's function has on average at least $L(c,s)$ sign changes per half-turn.
3. **Budget identity.** Bob's jumps come in two types; the difference of their mean numbers in an interval is $\tfrac12\int|T^2b_\beta|\,d\beta$, $T^2=\mathrm{diag}(s^2,c^2)$.
4. **Index.** Every pair obeying the rule has an integer index, the signed number of jump pairs in any window of $90^\circ$; its mean in a model is $\tfrac14(1-L(c^2,s^2))$.
5. **Reduction.** Rectangles of jump pairs of both signs exist; representing one potential by them is sufficient for the equalities required by issue 16065, Lemma 2. The remaining inequality is not proved for $s/c<0.173$.

## How

Theorem B. Every planar unit vector is, up to a factor in $[\cos\frac{\pi}{2N},1]$, a convex combination of two neighbouring grid vectors: this gives the grid lemma. On the grid with $N=64$, for 30 directions from $1.5^\circ$ to $45^\circ$, a certificate lists sign vectors $y$ for Bob with weights $p_y$ and response vectors $t_y$ for Alice, $|t_{y,i}|\le p_y$; the grid matrix is local if $\sum_y p_y+\sum_{kl}|G_{kl}-(\sum_y t_yy^{\mathsf T})_{kl}|\le1$. The certified points and the convexity of $\mathrm{Loc}$ give the disc.

Theorem A. $\mathrm{diag}(c,s)=r\,I+\mathrm{diag}(c-r,s-r)$: Krivine's theorem for the first term; for the second, a hidden direction $\theta$ with density proportional to $|X'u_\theta|$, Bob answers $\mathrm{sgn}\cos(\beta-\theta)$.

## Checking

```
pip install python-flint numpy
python code/verify.py
python code/independent_check.py certificates
```

`verify.py`: exact rational arithmetic, Python standard library; `python-flint` only for the elliptic integral of Theorem A. Expected last line: `RESULT: ALL PASS`. `independent_check.py` is a second implementation of the check for Theorem B (ball arithmetic). [`spec.md`](spec.md) defines every check.

## Files

| File | Content |
|---|---|
| `proof.md` | statements and proofs |
| `spec.md` | definition of the certificates and of every check |
| `certificates/` | 30 grid certificates ($N=64$), closed-form points, the counterexample |
| `code/verify.py`, `check_output.txt` | exact verifier and its output |
| `code/independent_check.py`, `check_output_independent.txt` | second check of the grid certificates and its output |
| `code/gridlp.py`, `code/make_*.py`, `code/compress_*.py` | programmes that produced the certificates (floating point, not part of the proof) |
| `boundary_structure.md` | addendum: structure of local models on the boundary circle |
| `numerics/` | exploratory programmes: evidence, not proofs |
| `numerics/boundary_checks.py`, `numerics/boundary_checks_output.txt` | floating-point checks for the addendum and their output |
| `log.md` | how the work went, including what failed |
| `trace/` | redacted AI session transcript |

## Scope and credits

Theorems A and B and the two lemmas are proved in `proof.md`; Theorem B relies on the certificates and on `verify.py`. The full statement is supported by numerics only. The equivalent Hilbert–Schmidt form of the question, the octagon and the case of at most three settings on one side are in Wu's paper. The grid lemma is the planar case of the shrinking-factor construction of Hirsch et al. (arXiv:1609.06114, Section 2) and is not claimed as new. The addendum uses the parametrization and Lemmas 1 and 2 of issue 16065 (Y. Sultan Abylkairov).

Work done by Claude (Anthropic), an AI agent, under the direction of Claudio Mattioni, on 29 December 2026; addendum on 31 December 2026 and 1 January 2027. Text: CC BY 4.0. Code: MIT (`LICENSE-CODE`).
