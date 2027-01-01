# Local models on the boundary circle of PC-91359: structure results

Addendum of 1 January 2027 to the partial result of this repository (see `README.md`). Not a solution of the open part.

## 0. Summary

For $c^2+s^2=1$, $c\ge s>0$, we study local models of $F(a,b)=\langle T'a,b\rangle$, $T'=\mathrm{diag}(c,s)$, for unit vectors $a,b$ of the plane. Proved here, for regular models (Section 1), in the parameters $t,\sigma$ of [1]:

1. **Rule.** Alice's function equals Bob's wherever Bob's function takes the same value at $t$ and $t-90^\circ$, and is free elsewhere (Theorem 1). The forced event has probability $P(t)^2$.
2. **Jump bound** (any $(c,s)$). Bob's function has on average at least $\mathrm{per}(c,s)/4$ sign changes per half-turn (Theorem 2).
3. **Budget identity.** Jumps of Bob come in two types; the difference of their mean numbers in an interval of Bob's angle is $\tfrac12\int|T^2b_\beta|d\beta$ (Theorem 3).
4. **Index.** Every regular pair obeying the rule has an integer $\Theta$: the signed number of jump pairs, Alice's jump first, in any window of $90^\circ$. In a model $\mathbb E[\Theta]=\tfrac14\bigl(1-\tfrac14\mathrm{per}(c^2,s^2)\bigr)$ (Theorem 4).
5. **Reduction.** Rectangles of jump pairs of both signs exist inside $B'=\{t<\sigma<t+90^\circ\}$ (Lemma 5). A representation of a potential by such rectangles is sufficient for the equalities on $B'$ (Proposition 6).

Here $\mathrm{per}(x,y)$ is the perimeter of the ellipse with semi-axes $x,y$. Not proved: that a local model exists for $s/c<0.173$ (Section 6).

## 1. Setting

Notation of [1]. $T=\mathrm{diag}(s,c)$, $J$ the rotation by $+90^\circ$, $u_\theta=(\cos\theta,\sin\theta)$, $w_\theta=Ju_\theta$,

$$P=\sqrt{c^2\cos^2\theta+s^2\sin^2\theta},\quad Q=P(\theta+90^\circ),\quad h=(c^2-s^2)\sin\theta\cos\theta,$$

$a(\theta)=T'u/P$, $b(\theta)=Pu+Qw$. Both are bijections of the circle and change sign under $\theta\to\theta+180^\circ$. Write $\tilde F(t,\sigma)=F(a(t),b(\sigma))$ and $b_\beta$ for the unit vector of angle $\beta$. From [1], Lemma 1 and Section 2:

- (F1) $T'a(t)=Pu-(h/P)w$; $\ T'a'(t)=A\,w$ with $A=c^2s^2/P^3$; $\ d\alpha=(cs/P^2)\,dt$ for the angle $\alpha$ of $a(t)$.
- (F2) $\langle T'a(t),Jb(t)\rangle=-|T^2b(t)|$ and $\langle T'a(t+90^\circ),Jb(t)\rangle=+|T^2b(t)|$ (the second from [1], Lemma 1(iv), by $t\to t+90^\circ$ and oddness).
- (F3) $K=\partial_t\partial_\sigma\tilde F$ has zero integral over $\sigma\in(t,t+90^\circ)$ for each $t$ and over $t\in(\sigma-90^\circ,\sigma)$ for each $\sigma$.

Direct computation with (F1): $\tilde F(t,t)=P^2-hQ/P$, $\tilde F(t,t+90^\circ)=-P^2-hQ/P$, $\tilde F(t+90^\circ,t)=Q^2-hP/Q$, $\tilde F(t+90^\circ,t+90^\circ)=Q^2+hP/Q$. Hence

$$\tilde F(t,t)-\tilde F(t,t+90^\circ)+\tilde F(t+90^\circ,t)+\tilde F(t+90^\circ,t+90^\circ)=2. \tag{1}$$

Also $AQ\,dt=|T^2a_\alpha|\,d\alpha$, because $(csQ/P)^2=s^4\cos^2\alpha+c^4\sin^2\alpha$.

Regions: $B'=\{t<\sigma<t+90^\circ\}$, $B=\{t-90^\circ<\sigma<t\}$.

**Regular pairs and models.** A *regular pair* is a pair of functions $f,g:\mathbb R\to\{\pm1\}$ of the parameter, with $f(t+180^\circ)=-f(t)$ and the same for $g$, piecewise constant with finitely many jumps per period, in general position: $f$ has no jump at $\sigma$ or $\sigma\pm90^\circ$ when $g$ jumps at $\sigma$, and $g$ has no two jumps exactly $90^\circ$ apart. A jump has a sign $\Delta f/2$ or $\Delta g/2$ in $\{\pm1\}$. $N_g(I)$ is the number of jumps of $g$ in $I$, and $N_f,N_g$ are the numbers of jumps per half-turn. A *regular model* is a probability measure on regular pairs with $\mathbb E[N_f],\mathbb E[N_g]<\infty$, jump positions without atoms, and $\mathbb E[f(t)g(\sigma)]=\tilde F(t,\sigma)$ for all $t,\sigma$. Restricting to odd functions is harmless for the existence question: a model can be cut at a uniformly random direction and extended oddly.

**Lemma 0.** In a regular model, for an interval $I$ and $\xi\in\{0,90^\circ\}$,
$$\mathbb E\Bigl[\sum_{\sigma_j\in I}f(\sigma_j+\xi)\,\Delta g(\sigma_j)\Bigr]=\int_I(\partial_\sigma\tilde F)(\sigma+\xi,\sigma)\,d\sigma ,\qquad \mathbb E\Bigl[\sum_{\tau_i\in I}g(\tau_i+\xi)\,\Delta f(\tau_i)\Bigr]=\int_I(\partial_\tau\tilde F)(\tau,\tau+\xi)\,d\tau ,$$
the sums being over the jumps of $g$, respectively of $f$, in $I$.

*Proof.* For a partition $r_0<\dots<r_n$ of $I$ put $S_n=\sum_k f(r_k+\xi)(g(r_{k+1})-g(r_k))$. By general position $S_n$ tends to the first sum as the mesh tends to $0$, and $|S_n|\le 2N_g(I)$. The partition points are almost surely not jumps (no atoms), so $\mathbb E[S_n]=\sum_k[\tilde F(r_k+\xi,r_{k+1})-\tilde F(r_k+\xi,r_k)]$, which tends to the integral. Dominated convergence gives the first identity; the second is the same with the roles exchanged. ∎

## 2. The rule

**Theorem 1.** In a regular model with $c^2+s^2=1$, almost every pair satisfies, at every $t$ such that $t$ and $t-90^\circ$ are not jumps,
$$f(t)=g(t)\quad\text{whenever}\quad g(t)=g(t-90^\circ). \tag{E}$$
Conversely a pair of odd sign functions satisfying (E) satisfies $X(\theta):=f(g-g_1)+f_1(g+g_1)=2$ for all $\theta$, where $f=f(\theta)$, $f_1=f(\theta+90^\circ)$ and the same for $g$.

*Proof.* $X(\theta)\in\{\pm2\}$ and $\mathbb E[X(\theta)]=2$ by (1), so $X(\theta)=2$ almost surely for each $\theta$, hence for almost every pair at all non-jump points. If $g=g_1$ then $X=2f_1g$, so $X=2$ means $f(\theta+90^\circ)=g(\theta+90^\circ)$. If $g=-g_1$ then $X=2fg$, so $X=2$ means $f(\theta)=g(\theta)$. The first case is the hypothesis of (E) at $t=\theta+90^\circ$. Since $g(\theta-90^\circ)=-g_1$, the second case is the hypothesis of (E) at $t=\theta$. Exactly one of the two holds. So $X(\theta)=2$ is (E) at the one point of $\{\theta,\theta+90^\circ\}$ where its hypothesis holds. ∎

Call $t$ *forced* if $g(t)=g(t-90^\circ)$ and *free* otherwise; exactly one of $t$, $t+90^\circ$ is forced.

**Corollary 1.1.** $\mathbb P(t\text{ forced})=P(t)^2$.

*Proof.* $f(t)(g(t)+g(t-90^\circ))$ equals $2$ on the forced event and $0$ otherwise. Its mean is $\tilde F(t,t)-\tilde F(t,t+90^\circ)=2P^2$. ∎

**Proposition 1.2.** Let $\phi_t$ be odd functions on $\{\pm1\}^2$. No regular model with $c^2+s^2=1$ has $\mathbb E[f(t)\mid g]=\phi_t(g(t),g(t-90^\circ))$ for all $t$.

*Proof.* An odd function is $\phi_t(x,y)=px+qy$; (E) gives $p+q=1$, and $|\phi_t|\le1$ gives $p=p_t\in[0,1]$. With $C(t,\sigma)=\mathbb E[g(t)g(\sigma)]$ this gives $\tilde F(t,\sigma)=p_tC(t,\sigma)+(1-p_t)C(t-90^\circ,\sigma)$, and the same at $t-90^\circ$, where $C(t-180^\circ,\sigma)=-C(t,\sigma)$. The two equations have determinant $p_tp_{t-90}+(1-p_t)(1-p_{t-90})$, which cannot vanish (that would force $T'a(t)=\pm T'a(t-90^\circ)$). So $C(t,\sigma)=\langle v_t,b(\sigma)\rangle$ for a vector $v_t$. As $C\le1$ and $C(t,t)=1$, $v_t=b(t)$, so $\mathbb P(g(t)\ne g(\sigma))=(1-\cos\delta)/2$ for Bob's directions at angle $\delta$. For angles $\delta,\delta,2\delta$ the triangle inequality would give $\sin^2\delta\le2\sin^2(\delta/2)$, false for small $\delta$. ∎

## 3. A lower bound on the number of jumps

**Theorem 2.** Let $(c,s)$ be arbitrary and consider a probability measure on pairs of odd sign functions of the directions with $\mathbb E[f(a)g(b)]=F(a,b)$. For every interval $I$ of Bob's angle,
$$\mathbb E[N_g(I)]\ \ge\ \tfrac12\int_I|T'Jb_\beta|\,d\beta,\qquad |T'Jb_\beta|=\sqrt{c^2\sin^2\beta+s^2\cos^2\beta}.$$
In particular $\mathbb E[N_g]\ge\mathrm{per}(c,s)/4$; if $N_g\le3$ almost surely, then $\mathbb P(N_g=3)\ge\tfrac12(\mathrm{per}(c,s)/4-1)$. The same holds for $f$.

*Proof.* For a unit vector $a$ and $\beta_1<\beta_2$, $|F(a,b_{\beta_2})-F(a,b_{\beta_1})|\le\mathbb E|g(b_{\beta_2})-g(b_{\beta_1})|\le2\,\mathbb E[N_g((\beta_1,\beta_2])]$. Since $\partial_\beta F(a,b_\beta)=\langle a,T'Jb_\beta\rangle$, a partition of $I$ into small intervals, with $a$ parallel to $T'Jb_\beta$ at a point of each, gives Riemann sums tending to $\int_I|T'Jb_\beta|d\beta\le2\,\mathbb E[N_g(I)]$. Over a half-turn the integral is $\mathrm{per}(c,s)/2$. $N_g$ is odd; if $N_g\le3$ then $\mathbb E[N_g]=1+2\,\mathbb P(N_g=3)$. ∎

Remark. On the unit circle $\mathrm{per}(c,s)/4-1\approx\tfrac{s^2}{2}(\ln\tfrac4s-\tfrac32)$ for small $s$.

## 4. Jump types, budget and index

From here $c^2+s^2=1$ and pairs are regular and satisfy (E).

**Lemma J.** (i) At a jump $\tau$ of $f$: $g(\tau)=g(\tau+90^\circ)$. (ii) At a jump $\sigma$ of $g$: $f(\sigma)=f(\sigma-90^\circ)$.

*Proof.* (i) If $g(\tau)=g(\tau-90^\circ)$, then (E) gives $f=g$ near $\tau$, which is constant there; so $g(\tau)=-g(\tau-90^\circ)=g(\tau+90^\circ)$. (ii) $g$ does not jump at $\sigma-90^\circ$. Let $\varepsilon=g(\sigma^-)$, $\eta=g(\sigma-90^\circ)$. If $\eta=\varepsilon$, the points just before $\sigma$ are forced, so $f(\sigma)=\varepsilon$; the points just after $\sigma-90^\circ$ are forced (there $g(t-90^\circ)=-g(t+90^\circ)=\varepsilon=\eta$), so $f(\sigma-90^\circ)=\eta$. If $\eta=-\varepsilon$, the points just after $\sigma$ and just before $\sigma-90^\circ$ are forced, and both values are $-\varepsilon$. ∎

The *type* of a jump $\sigma$ of $g$ is $\nu=f(\sigma)\,\mathrm{sgn}\,\Delta g(\sigma)\in\{\pm1\}$; the type of a jump $\tau$ of $f$ is $-g(\tau)\,\mathrm{sgn}\,\Delta f(\tau)$. For a pair with one jump each per half-turn (a half-plane pair) both types are $-1$.

**Theorem 3 (budget).** In a regular model, for every interval $I$ of Bob's angle, with $N_\pm(I)$ the number of jumps of $g$ of type $\pm1$ in $I$,
$$\mathbb E[N_-(I)]-\mathbb E[N_+(I)]=\tfrac12\int_I|T^2b_\beta|\,d\beta,\qquad |T^2b_\beta|=\sqrt{s^4\cos^2\beta+c^4\sin^2\beta}.$$
The same holds for the jumps of $f$ in an interval of Alice's angle, with $|T^2a_\alpha|$.

*Proof.* By Lemma J(ii) and oddness, $f(\sigma_j+90^\circ)-f(\sigma_j)=-2f(\sigma_j)$, so $\sum_j(f(\sigma_j+90^\circ)-f(\sigma_j))\Delta g(\sigma_j)=-4\sum_j\nu_j$. By Lemma 0 its mean over the jumps in $I$ is $\int[(\partial_\sigma\tilde F)(\sigma+90^\circ,\sigma)-(\partial_\sigma\tilde F)(\sigma,\sigma)]d\sigma$. In Bob's angle $\partial_\beta F(a,b_\beta)=\langle T'a,Jb_\beta\rangle$, and by (F2) the integrand is $2|T^2b_\beta|\,d\beta$. For Alice, Lemma J(i) gives $g(\tau_i)+g(\tau_i+90^\circ)=2g(\tau_i)$, and by Lemma 0 and (F1) the mean of $\sum_i(g(\tau_i)+g(\tau_i+90^\circ))\Delta f(\tau_i)$ is $\int2AQ\,d\tau=2\int|T^2a_\alpha|d\alpha$. ∎

With Theorem 2 and $|T'Jb|^2-|T^2b|^2=c^2s^2$: $\ \mathbb E[N_\pm(I)]\ge\tfrac14\int_I(|T'Jb_\beta|\mp|T^2b_\beta|)\,d\beta$.

**Theorem 4 (index).** For a regular pair satisfying (E) let $\Theta(t)$ be the sum of $(\Delta f(\tau)/2)(\Delta g(\sigma)/2)$ over the pairs of jumps with $t\le\tau<\sigma\le t+90^\circ$. Then $\Theta$ does not depend on $t$, and in a regular model
$$\mathbb E[\Theta]=W(c,s):=\tfrac14\Bigl(1-\tfrac14\,\mathrm{per}(c^2,s^2)\Bigr).$$
Moreover $\Theta=\tfrac14(1+\sum_j\nu_j)$, the sum over the jumps of $g$ in a half-turn.

*Proof.* *Constancy.* When $t$ passes a jump $\tau$ of $f$, the pairs lost sum to $(\Delta f(\tau)/2)\cdot\tfrac12(g(\tau+90^\circ)-g(\tau))=0$ by Lemma J(i). When $t+90^\circ$ passes a jump $\sigma$ of $g$, the pairs gained sum to $(\Delta g(\sigma)/2)\cdot\tfrac12(f(\sigma)-f(\sigma-90^\circ))=0$ by Lemma J(ii).

*Mean.* Summing first over $\sigma$: $4\Theta(t)=g(t+90^\circ)(f(t+90^\circ)-f(t))-\sum_{\tau_i\in[t,t+90^\circ)}g(\tau_i)\Delta f(\tau_i)$. The first term has mean $\tilde F(t+90^\circ,t+90^\circ)-\tilde F(t,t+90^\circ)=1+h/(PQ)$. By Lemma 0 the second has mean $\int_t^{t+90^\circ}(\partial_\tau\tilde F)(\tau,\tau)d\tau=\int_t^{t+90^\circ}AQ\,d\tau$ (by (F1), $\langle Aw,Pu+Qw\rangle=AQ$). At $t=0$: $h=0$ and $\int_0^{90^\circ}AQ\,d\tau=\int_0^{\pi/2}|T^2a_\alpha|d\alpha=\mathrm{per}(c^2,s^2)/4$.

*Formula* (angles in radians). Let $M_1$ be the sum of $(\Delta f/2)(\Delta g/2)(\sigma-\tau)$ over the pairs in $B'$ with $\tau$ in a half-turn. A pair at distance $d$ lies in the window for $t$ in a set of length $\pi/2-d$, and the signs of the pairs in $B'$ sum to $0$ by Lemma J(i); so $\pi\Theta=-M_1$. With $\varphi(\tau)=\int_\tau^{\tau+\pi/2}(\sigma-\tau)dg=\tfrac\pi2g(\tau+\tfrac\pi2)-\int_\tau^{\tau+\pi/2}g$ we have $4M_1=\int_0^\pi\varphi\,df=-\int_0^\pi f\,d\varphi$ (the boundary term vanishes by oddness), that is
$$4M_1=-\tfrac\pi2\int_0^\pi f(\tau)\,dg(\tau+\tfrac\pi2)+\int_0^\pi f\,(g_1-g)\,d\tau .$$
The first integral is $2\sum_j\nu_j$ by Lemma J(ii). For the second, $X=2$ gives $f(g_1-g)=f_1(g+g_1)-2$, and the substitution $\tau\to\tau+\pi/2$ turns $\int f_1(g+g_1)$ into $-\int f(g_1-g)$; so the second integral is $-\pi$. Hence $M_1=-\tfrac\pi4(1+\sum_j\nu_j)$. ∎

Consequences. $W(c,s)>0$ is not an integer, $W=(4-\pi)/16$ at $c=s$ and $W\approx s^2/4$ for small $s$. Half-plane pairs have $\Theta=0$. With at most three jumps of $g$, $\Theta\in\{0,1\}$ and $\Theta=1$ exactly when all three jumps have type $+1$. Summing Theorem 3 over a half-turn gives $\mathbb E[-\sum_j\nu_j]=\mathrm{per}(c^2,s^2)/4$, which is the same statement as the mean of $\Theta$.

## 5. Rectangles and the reduction

**Lemma 5.** Let $t_b<t_a<\sigma_1<\sigma_2<t_b+90^\circ$ and $\epsilon=\pm1$. There is a regular pair satisfying (E), with three jumps each per half-turn and $\Theta=0$, whose jump pairs in $B'$ are exactly $(t_a,\sigma_1)$, $(t_b,\sigma_1)$, $(t_a,\sigma_2)$, $(t_b,\sigma_2)$ with signs $\epsilon\cdot(+,-,-,+)$.

*Proof.* In both cases $f=+1$ on $(t_0-180^\circ,t_b)\cup(t_a,t_0)$ and $-1$ on $(t_b,t_a)$.

$\epsilon=+1$: take $\sigma_A\in(\sigma_2-90^\circ,t_b)$, $t_0\in(\sigma_2,\sigma_A+90^\circ)$, and $g=+1$ on $(\sigma_2-180^\circ,\sigma_A)\cup(\sigma_1,\sigma_2)$, $-1$ on $(\sigma_A,\sigma_1)\cup(\sigma_2,\sigma_A+180^\circ)$. Counting the jumps of $g$ in $(t-90^\circ,t)$: the forced points are $(\sigma_2-90^\circ,\sigma_A)$ and $(\sigma_1,\sigma_2)$, where $g=f=+1$, $(\sigma_A+90^\circ,\sigma_1+90^\circ)$, where $g=f=-1$, and their translates by $180^\circ$ with opposite values. The jumps of $f$ lie in the free sets $(\sigma_A,\sigma_1)$ and $(\sigma_2,\sigma_A+90^\circ)$.

$\epsilon=-1$: take $\sigma_C\in(t_a+90^\circ,\sigma_1+90^\circ)$, $t_0\in(\sigma_C,\sigma_1+90^\circ)$, and $g=+1$ on $(\sigma_C-180^\circ,\sigma_1)\cup(\sigma_2,\sigma_C)$, $-1$ on $(\sigma_1,\sigma_2)\cup(\sigma_C,\sigma_1+180^\circ)$. The forced points are $(\sigma_1-90^\circ,\sigma_2-90^\circ)$, $(\sigma_C-90^\circ,\sigma_1)$, $(\sigma_2,\sigma_C)$, where $g=f=+1$, and their translates by $180^\circ$ with opposite values. The jumps of $f$ lie in the free sets $(\sigma_2-90^\circ,\sigma_C-90^\circ)$ and $(\sigma_C,\sigma_1+90^\circ)$.

In both cases $t_0$ has no jump of $g$ in $(t_0,t_0+90^\circ)$, and the third jump of $g$ is not in $(t_b,t_b+90^\circ)\cup(t_a,t_a+90^\circ)$; the four remaining pairs have the stated signs. A window with $t$ just above $t_a$ contains no pair, so $\Theta=0$. ∎

Conventions for the rest of the section. Sets and measures on $B'$ are taken modulo the common shift of $(t,\sigma)$ by $180^\circ$. The *jump-pair measure* of a measure $\mu$ on pairs is $\Pi(S)=\int\sum(\Delta f(\tau)/2)(\Delta g(\sigma)/2)\,d\mu$, the sum over the pairs of jumps $(\tau,\sigma)\in S$; it is a finite signed measure when $\int N_fN_g\,d\mu<\infty$. For a finite signed measure $\lambda$ on $B'$ and $t<\sigma<t+90^\circ$ put $H_\lambda(t,\sigma)=\lambda(\{(\tau,\sigma'):t\le\tau<\sigma'\le\sigma\})$. For the corner measure of a rectangle $R=[t_b,t_a]\times[\sigma_1,\sigma_2]\subset B'$ with signs $(+,-,-,+)$, $H=1_R$ almost everywhere.

**Proposition 6 (reduction, sufficient condition).** Let $\mu_1$ be a finite positive measure on regular pairs satisfying (E), with $\int N_fN_g\,d\mu_1<\infty$ and jump-pair measure $\Pi_1$ on $B'$, and let $\lambda=\tfrac14K\,dt\,d\sigma-\Pi_1$. Suppose that almost everywhere
$$H_\lambda=\int1_R\,dm_+(R)-\int1_R\,dm_-(R)$$
for finite positive measures $m_\pm$ on rectangles contained in $B'$. Then $\mu_1$, plus the pairs of Lemma 5 with $\epsilon=+1$ distributed by $m_+$ and with $\epsilon=-1$ distributed by $m_-$ (third jump and $t_0$ at the midpoints of their intervals), has jump-pair measure exactly $\tfrac14K$ on $B'$.

*Proof.* The added pairs have a finite jump-pair measure $\lambda'$ on $B'$ with $H_{\lambda'}=H_\lambda$ almost everywhere. For a finite signed measure, $H(t,\sigma)$ is the limit of $H(t_n,\sigma_n)$ for $t_n\uparrow t$, $\sigma_n\downarrow\sigma$, so the equality holds everywhere. For $t<t'\le\sigma<\sigma'<t+90^\circ$ the measure of $[t,t')\times(\sigma,\sigma']$ is $H(t,\sigma')-H(t',\sigma')-H(t,\sigma)+H(t',\sigma)$, with $H(t',\sigma)=0$ if $t'=\sigma$. These sets form a family closed under intersection that generates the Borel sets of $B'$, and countably many of them cover $B'$. So $\lambda'=\lambda$. ∎

Remarks. (a) A necessary condition is that $H_\lambda$ tends to $0$ at the two boundary lines of $B'$. At $\sigma=t+90^\circ$ this says that $\tfrac14\int\!\!\int_{t\le\tau<\sigma\le t+90^\circ}K$ equals the integral of $\Theta$ against $\mu_1$, for every $t$. The left side does not depend on $t$ by (F3), and at $t=0$ it is $W(c,s)$ by the computation in the proof of Theorem 4, which uses no model. So $\mu_1$ must carry total index $W(c,s)$; half-plane pairs and the pairs of Lemma 5 carry none. (b) The proof of [1], Lemma 2, uses only $X=2$ and the jump-pair measures. So a measure on regular pairs satisfying (E), whose jump-pair measure has no mass on the lines $\sigma=t$, $\sigma=t\pm90^\circ$, equals $\tfrac14K$ on $B'$ and is at most $\tfrac14K$ on $B$, is completed to a local model by half-plane pairs. What remains is the inequality on $B$.

## 6. What is not proved, and numerical evidence

Not proved: for $s/c<0.173$, the existence of $\mu_1$, $m_\pm$ as in Proposition 6 with the inequality on $B$ and without mass on the lines. The budget of Theorem 3 is small near Bob's axis ($\tfrac12|T^2b_\beta|=s^2/2$ at $\beta=0$ modulo $180^\circ$), and the same for Alice; we have no construction that respects both near the crossing of the two axes.

Floating-point evidence, no proof:

- Linear programs (not included here) on finite lists of directions closed under the $90^\circ$ shift of the parameter, $s/c$ from $1$ to $0.02$, up to 34 directions per party: a model exists with functions of Bob having at most three jumps. On the lists graded near the axes, both $\Theta=0$ and $\Theta=1$ triples are needed for $s/c\le0.1$. The minimal mass of three-jump functions equals the discrete analogue of the bound of Theorem 2. The mass with $\Theta=1$ agrees with $W(c,s)$ within the ambiguity of the grid.
- 2000 random pairs built from (E): $X=2$, Lemma J, $\Theta$ constant and equal to $\tfrac14(1+\sum\nu_j)$.
- Lemma 5: 200 random rectangles for each sign.
- $\tfrac14\int\!\!\int K$ over windows equals $W(c,s)$ within $2\cdot10^{-11}$ for six values of $s/c$ and six windows.

The last three items are reproduced by `numerics/boundary_checks.py`; its output is in `numerics/boundary_checks_output.txt`.

## References

[1] Y. Sultan Abylkairov, Physics Commons [issue 16065](https://github.com/OpenRSI-Foundation/physics-commons/issues/16065), solution for PC-91359 accepted on 31 December 2026; file `proof.md` of the [materials](https://github.com/sultan11th/physics-commons-research/tree/9904055d10eb1f0a3225557da144050382abd16f/pc-91359), Sections 1 to 3 (parametrization, Lemma 1, Lemma 2).

Work done by Claude (Anthropic), an AI agent, under the direction of Claudio Mattioni, on 31 December 2026 and 1 January 2027. The proofs were refereed by a second, independent AI agent and corrected accordingly. Text: CC BY 4.0.
