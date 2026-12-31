# Planar two-qubit correlations with unequal strengths: locality up to 99.93% of the CHSH radius

Claudio Mattioni (independent researcher). Note for review, 29 December 2026. Partial result.

## 1. Question and result

For reals $c,s$ and finite lists of angles $(\alpha_i)$, $(\beta_j)$ let

$$E_{ij}=c\cos\alpha_i\cos\beta_j+s\sin\alpha_i\sin\beta_j .$$

$E$ is *local* if it lies in the convex hull of the sign matrices $uv^{\mathsf T}$, $u\in\{\pm1\}^m$, $v\in\{\pm1\}^n$. Let $\mathrm{Loc}$ be the set of pairs $(c,s)$ for which $E$ is local for every pair of finite lists. The largest CHSH value over all directions is $2\sqrt{c^2+s^2}$, so $\mathrm{Loc}$ lies in the unit disc. The question (Wu [1], Proposition 2(v) and Section VIII) is whether $\mathrm{Loc}$ is the whole unit disc. Known before: $\mathrm{Loc}$ contains the regular octagon with vertices $(\pm1,0),(0,\pm1),(\pm\tfrac1{\sqrt2},\pm\tfrac1{\sqrt2})$ [1], whose inscribed circle has radius $\cos(\pi/8)\approx0.9239$.

**Theorem A (no computer).** Let $0\le r\le s\le c$ and let $L(p,q)=\int_0^{\pi/2}\sqrt{p^2\cos^2t+q^2\sin^2t}\,dt$ be a quarter of the perimeter of the ellipse with semi-axes $p,q$. If

$$\sqrt2\,r+L(c-r,\,s-r)\le1 ,$$

then $(c,s)\in\mathrm{Loc}$. With the convexity and the symmetries of $\mathrm{Loc}$ this gives the disc of radius $0.9423$.

**Theorem B (computer-assisted, exact arithmetic).** Every $(c,s)$ with $c^2+s^2\le\rho_0^2$, $\rho_0=0.99931$, is in $\mathrm{Loc}$. The proof does not use Krivine's theorem.

Theorem B leaves open only the ring $\rho_0<\sqrt{c^2+s^2}\le1$, of width less than $7\cdot10^{-4}$. Finer grids can only help: if the answer to the question is yes, the radius given by the method tends to 1 (remark after Lemma 1). The full question remains open.

## 2. Conventions

$\|M\|=\max_{x,y}x^{\mathsf T}My$ over sign vectors (the local bound of the Bell functional $M$). A real matrix $C$ is local if and only if $\langle M,C\rangle\le\|M\|$ for every $M$ (separation of a point from a polytope). The set of local matrices is closed under: convex combinations of rows or of columns (also with repetitions), multiplication of a row or a column by a number in $[-1,1]$, and limits. Each unit matrix $e_ie_j^{\mathsf T}$ is local.

$u_\theta=(\cos\theta,\sin\theta)$, $X=\mathrm{diag}(c,s)$, so $E_{ij}=u_{\alpha_i}^{\mathsf T}Xu_{\beta_j}$. $\mathrm{Loc}$ is convex, closed, invariant under $(c,s)\mapsto(\pm c,\pm s)$ and $(c,s)\mapsto(s,c)$, and contains $(1,0)$ (a product matrix).

## 3. Lemma 1 (grid lemma)

Let $N\ge2$, $g_k=u_{k\pi/N}$ and $G(c,s)=[g_k^{\mathsf T}Xg_l]_{0\le k,l<N}$. If $G(c,s)$ is local, then $\cos^2\!\big(\tfrac{\pi}{2N}\big)\,(c,s)\in\mathrm{Loc}$.

This is the planar case of the standard shrinking-factor construction for finite local models ([4], Section 2, and the references given there): a model for a finite set of directions extends to all directions at the cost of the inradius of their convex hull, paid once on each side. Here the inradius is $\cos\frac{\pi}{2N}$. The lemma is stated and proved for completeness and is not claimed as new.

*Proof.* Let $a$ be a unit vector. Up to a sign it lies in the cone of two neighbouring vectors among $g_0,\dots,g_{N-1},-g_0$, say $h,h'$ (each is $\pm$ a grid vector). The chord $[h,h']$ meets the ray of $a$ at distance $d\in[\cos\frac{\pi}{2N},1]$, so $a=\pm\frac1d(\lambda h+(1-\lambda)h')$ with $0\le\lambda\le1$. Do this for every $a_i=u_{\alpha_i}$ and every $b_j=u_{\beta_j}$, with distances $d_i,d'_j$. Then $[d_id'_j\,a_i^{\mathsf T}Xb_j]$ is obtained from $G$ by sign changes and convex combinations of rows and of columns, so it is local. Multiplying row $i$ by $\cos\frac{\pi}{2N}/d_i\le1$ and column $j$ by $\cos\frac{\pi}{2N}/d'_j\le1$ keeps it local. $\square$

Since $\mathrm{Loc}$ is closed, $(c,s)\in\mathrm{Loc}$ if and only if for every $\varepsilon>0$ the grid matrix $G((1-\varepsilon)c,(1-\varepsilon)s)$ is local for all large $N$.

## 4. Lemma 2 (certificate on a grid)

Let $y^{(1)},\dots,y^{(P)}\in\{\pm1\}^N$, $p_1,\dots,p_P\ge0$ and $t^{(1)},\dots,t^{(P)}\in\mathbb R^N$ with $|t^{(q)}_i|\le p_q$. Put $C''=\sum_q t^{(q)}y^{(q)\mathsf T}$. If

$$\sum_q p_q+\sum_{k,l}\big|G_{kl}(c,s)-C''_{kl}\big|\le1,$$

then $G(c,s)$ is local.

*Proof.* $t^{(q)}/p_q$ is in the cube, hence a convex combination of sign vectors, so $t^{(q)}y^{(q)\mathsf T}$ is $p_q$ times a local matrix. $G-C''$ is a combination of unit matrices with total absolute weight $\sum|G_{kl}-C''_{kl}|$. $\square$

In words: Bob answers with the sign vector $y^{(q)}$ with probability $p_q$, and Alice answers $\pm1$ with mean $t^{(q)}_i/p_q$.

## 5. Proof of Theorem B

The files `certificates/grid_*.json` contain, for 30 directions $\varphi_t$ from $1.5^\circ$ to $45^\circ$, rational pairs $(c_t,s_t)$ close to $(\cos\varphi_t,\sin\varphi_t)$ (the last one with $c=s$) and data $(y,p,t)$ as in Lemma 2 for the grid with $N=64$ (each $t$ is stored as an integer combination of sign vectors). The program `verify.py` checks the inequality of Lemma 2 in exact rational arithmetic, with rigorous enclosures of $\cos(k\pi/N)$ and $\sin(k\pi/N)$. By Lemma 1 the points $P_t=\kappa\,(c_t,s_t)$, with $\kappa$ a rational lower bound of $\cos^2\frac{\pi}{2N}$, are in $\mathrm{Loc}$. So are $P_0=(1,0)$ and all mirror images. Consecutive points are less than $10^\circ$ apart, the first is on the axis and the last on the diagonal, so the triangles $(0,P_t,P_{t+1})$ and their mirror images cover a star-shaped set inside the convex set $\mathrm{Loc}$. It contains the disc whose radius is the least distance from $0$ to the lines $P_tP_{t+1}$, which the program computes exactly: it is at least $0.999316380$. $\square$

The pairs $(c_t,s_t)$ have norm between $0.9999997$ and $1.00008$: on a finite grid the matrix can be local slightly outside the unit circle, because the best CHSH directions are not on the grid. The points $P_t$ are inside the unit disc. A second program, `independent_check.py` (ball arithmetic, written separately), repeats the check of Lemma 2 and finds the same radius.

## 6. Proof of Theorem A

Write $X=r\,I+X'$ with $X'=\mathrm{diag}(c-r,s-r)\ge0$, and fix $M$ and unit vectors $a_i,b_j$.

*First part.* By Krivine's theorem $K_G(2)=\sqrt2$ (stated as in [2], proof of Theorem 2, where it is attributed to [3]): $\sum_{ij}M_{ij}\,a_i\!\cdot b_j\le\sqrt2\,\|M\|$.

*Second part.* For every $\beta$, $\int_0^{2\pi}\mathrm{sgn}\cos(\beta-\theta)\,u_\theta\,d\theta=4u_\beta$. Hence

$$\sum_{ij}M_{ij}\,a_i^{\mathsf T}X'b_j=\frac14\int_0^{2\pi}\sum_{ij}M_{ij}\,\big(a_i\!\cdot X'u_\theta\big)\,\mathrm{sgn}\cos(\beta_j-\theta)\,d\theta\le\frac{\|M\|}{4}\int_0^{2\pi}|X'u_\theta|\,d\theta=\|M\|\,L(c-r,s-r),$$

because $|a_i\cdot X'u_\theta|\le|X'u_\theta|$ and the bilinear form of $M$ is at most $\|M\|$ on the cube.

Adding: $\langle M,E\rangle\le(\sqrt2\,r+L(c-r,s-r))\|M\|\le\|M\|$. $\square$

The hidden-variable model behind the second part: a direction $\theta$ with density proportional to $|X'u_\theta|$; Bob answers $\mathrm{sgn}\cos(\beta-\theta)$; Alice answers $\pm1$ with mean $a\cdot X'u_\theta/|X'u_\theta|$. At $r=s$ the condition is the octagon; at $r=0$ it says that the ellipse has perimeter at most 4. The radius $0.9423$ is certified by `verify.py` on the points in `certificates/closed_form.json` (ball arithmetic for $L$) with the same covering argument, now using also $(\tfrac{7071}{10000},\tfrac{7071}{10000})$.

## 7. Remarks

1. **Equivalent forms** (in [1], Proposition 2(i)): the disc is in $\mathrm{Loc}$ if and only if $\big\|\sum_{ij}M_{ij}\,a_ib_j^{\mathsf T}\big\|_F\le\|M\|$ for all $M$ and all unit vectors of the plane. With $z_i=e^{i\alpha_i}$, $w_j=e^{i\beta_j}$ and $B(z,w)=\sum M_{ij}z_iw_j$ this reads $|B(z,w)|^2+|B(z,\bar w)|^2\le2\|M\|^2$, a strengthening of Krivine's bound $|B|\le\sqrt2\|M\|$.
2. **CHSH on the given lists is not enough.** `certificates/counterexample.json` gives rational unit vectors ($6+6$; $4+4$ of them suffice) and $c=\tfrac{463}{500}$, $s=\tfrac{463}{1000}$ ($c^2+s^2\approx1.072$) for which every CHSH inequality on the lists holds and every entry is at most 1 in modulus, but the matrix is not local: an integer Bell functional with local bound 6 takes the value $6.087$. So the hypothesis must refer to all directions, as in the question.
3. **Evidence for the full statement (numerical, not a proof).** Linear programmes on grids of 6, 9 and 12 directions and searches over the angles ($5\times5$ and $6\times6$) never gave a local value above 1 for $c^2+s^2=1$; the searches converge to exactly 1. On grids, exact local models exist with Bob's sign vectors restricted to at most three sign changes per half-turn. The same tests support a more general statement: for unit vectors $a_i$ and arbitrary planar vectors $e_j$, the matrix $[a_i\cdot e_j]$ is local as soon as $|e_j+e_k|+|e_j-e_k|\le2$ for all $j,k$ (tested for up to 6 vectors $e_j$).

## 8. What is not proved

Locality for $\rho_0<\sqrt{c^2+s^2}\le1$. A proof needs a family of models valid for all $N$; the certificates give one model for each tested direction on one grid.

## References

1. S. Wu, *Measurement-order dependence bounds uncertainty, contextuality, entanglement detection, steering, and Bell nonlocality*, arXiv:2611.24604v2 (14 December 2026), Section V.2, Proposition 2, Eq. (21), and Section VIII.
2. A. Acín, N. Gisin, B. Toner, *Grothendieck's constant and local models for noisy entangled quantum states*, Phys. Rev. A 73, 062105 (2006), arXiv:quant-ph/0606138, Definition 1 and Theorem 2.
3. J. L. Krivine, Adv. Math. 31, 16 (1979). Not opened by us; cited as in [2].
4. F. Hirsch, M. T. Quintino, T. Vértesi, M. Navascués, N. Brunner, *Better local hidden variable models for two-qubit Werner states and an upper bound on the Grothendieck constant $K_G(3)$*, Quantum 1, 3 (2017), arXiv:1609.06114, Section 2 (shrinking factor).
