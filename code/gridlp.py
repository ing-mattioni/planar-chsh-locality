# Floating-point search for local decompositions of the grid matrix (not part of the proof).
#
#   G_kl = c cos(k pi/N) cos(l pi/N) + s sin(k pi/N) sin(l pi/N),   k, l = 0..N-1
#   W    = min sum_j w_j   subject to   sum_j w_j u_j v_j^T = G,  w >= 0,  u_j, v_j sign vectors.
#
# Column generation with a dense primal-dual interior-point master.  G is invariant under
# transposition and under the reflection theta -> -theta of both parties, so columns are averaged over
# this group of order 4 and only one entry per orbit is kept.
# Index convention: a sign vector on 0..N-1 is extended to Z_2N by v(k + N) = -v(k).
import itertools
import time
import numpy as np
from scipy.linalg import cho_factor, cho_solve


def patterns(N, kmax):
    """All antisymmetric sign patterns with an odd number <= kmax of changes per half-turn (one per pair ±v)."""
    out = []
    for k in range(1, kmax + 1, 2):
        pos = np.array(list(itertools.combinations(range(1, N + 1), k)))
        # change between index p-1 and p, for p = 1..N (p = N is the wrap to index N = -index 0)
        chg = np.zeros((len(pos), N + 1), dtype=np.int64)
        np.add.at(chg, (np.arange(len(pos))[:, None], pos), 1)
        out.append(1 - 2 * (np.cumsum(chg, axis=1)[:, :N] % 2))
    return np.concatenate(out).astype(np.int8)


class Grid:
    def __init__(self, N):
        self.N = N
        idx = np.arange(N)
        self.ridx = (-idx) % N                       # reflection k -> -k, with sign
        self.rsgn = np.where(idx == 0, 1, -1)
        rep, sgn_ok = {}, []
        K, L = [], []
        for k in range(N):
            for l in range(N):
                orb = [(k, l, 1), (l, k, 1)]
                s = self.rsgn[k] * self.rsgn[l]
                orb += [(self.ridx[k], self.ridx[l], s), (self.ridx[l], self.ridx[k], s)]
                if any((a, b) == (k, l) and t < 0 for a, b, t in orb):
                    continue                         # entry forced to vanish by symmetry
                if min((a, b) for a, b, _ in orb) == (k, l):
                    K.append(k)
                    L.append(l)
        self.K = np.array(K)
        self.L = np.array(L)
        self.m = len(K)
        self.mult = 1 / self.full_dual(np.ones(self.m))[self.K, self.L]     # size of each orbit

    def reflect(self, V):
        return V[:, self.ridx] * self.rsgn

    def columns(self, U, V):
        """Group averages of u v^T restricted to orbit representatives; shape (m, number of pairs)."""
        U = U.astype(np.float64)
        V = V.astype(np.float64)
        Ur, Vr = self.reflect(U), self.reflect(V)
        K, L = self.K, self.L
        return ((U[:, K] * V[:, L] + V[:, K] * U[:, L] + Ur[:, K] * Vr[:, L] + Vr[:, K] * Ur[:, L]) / 4).T

    def images(self, U, V):
        """The images of the pairs (u, v) under the symmetry group."""
        Ur, Vr = self.reflect(U), self.reflect(V)
        yield from ((U, V), (V, U), (Ur, Vr), (Vr, Ur))

    def target(self, c, s):
        t = np.pi / self.N
        return c * np.cos(self.K * t) * np.cos(self.L * t) + s * np.sin(self.K * t) * np.sin(self.L * t)

    def full_dual(self, y):
        E = np.zeros((self.N, self.N))
        E[self.K, self.L] = y
        F = E + E.T
        s = self.rsgn[:, None] * self.rsgn[None, :]
        return (F + F[np.ix_(self.ridx, self.ridx)] * s) / 4


class DiagonalGrid(Grid):
    """Case c = s: G_kl = c cos((k - l) pi/N) is also invariant under simultaneous rotations.  Columns are averaged
    over the whole dihedral group, and the rows are the differences d = k - l = 0..N/2-1 (N even)."""

    def __init__(self, N):
        super().__init__(N)
        self.K, self.L = np.arange(N // 2), np.zeros(N // 2, dtype=int)
        self.m = N // 2
        self.mult = 1 / self.full_dual(np.ones(self.m))[self.K, self.L]

    def _corr(self, U, V):
        """(1/N) sum_k u(k + d) v(k), with u(k + N) = -u(k)."""
        E = np.concatenate([U, -U], axis=1)
        return np.array([(E[:, d:d + self.N] * V).sum(axis=1) for d in range(self.m)]) / self.N

    def columns(self, U, V):
        U, V = U.astype(np.float64), V.astype(np.float64)
        return (self._corr(U, V) + self._corr(V, U)) / 2

    def full_dual(self, y):
        N = self.N
        F = np.zeros((N, N))
        k = np.arange(N)
        for d in range(self.m):
            F[(k + d) % N, k] += np.where(k + d < N, 1, -1) * y[d] / N
        return (F + F.T) / 2

    def images(self, U, V):
        N = self.N
        for X, Y in ((U, V), (V, U)):
            EX, EY = np.concatenate([X, -X], axis=1), np.concatenate([Y, -Y], axis=1)
            for j in range(N):
                yield EX[:, j:j + N], EY[:, j:j + N]


def make_grid(N, c, s):
    return DiagonalGrid(N) if c == s and N % 2 == 0 else Grid(N)


def ipm(A, b, e, gap_tol, cost=None, maxit=60):
    """min cost.x + sum(z+ + z-)  subject to  A x + e (z+ - z-) = b,  x, z+, z- >= 0.

    Dense Mehrotra predictor-corrector; default cost 1.  The columns ±e_i stand for the unit matrices
    (orbit averages), which are themselves local; they keep the problem strictly feasible.
    Returns x, z = z+ - z-, the multipliers y, the reduced costs of x and the iteration count."""
    m, n = A.shape
    f = np.concatenate([np.ones(n) if cost is None else cost, np.ones(2 * m)])

    def mul(v):
        return A @ v[:n] + e * (v[n:n + m] - v[n + m:])

    def tmul(y):
        return np.concatenate([A.T @ y, e * y, -e * y])

    def factor(d):
        B = A * np.sqrt(d[:n])
        H = B @ B.T
        H[np.diag_indices(m)] += e * e * (d[n:n + m] + d[n + m:])
        return cho_factor(H, overwrite_a=True, check_finite=False)

    cf = factor(np.ones(n + 2 * m))
    x = tmul(cho_solve(cf, b))
    y = cho_solve(cf, mul(f))
    s = f - tmul(y)
    x = x + max(-1.5 * x.min(), 0) + 1e-3 * abs(b).max()
    s = s + max(-1.5 * s.min(), 0) + 1e-2
    x += 0.5 * (x @ s) / s.sum()
    s += 0.5 * (x @ s) / x.sum()
    nb = 1 + np.linalg.norm(b)
    best = None
    for it in range(maxit):
        rp = b - mul(x)
        rd = f - tmul(y) - s
        mu = x @ s / len(x)
        gap = x @ s / (1 + abs(f @ x))
        err = max(gap, np.linalg.norm(rp) / nb, np.abs(rd).max())
        if best is None or err < best[0]:
            best = (err, x, y, s, it)
        if (gap < gap_tol and np.linalg.norm(rp) / nb < 1e-10) or it - best[4] > 8:
            break
        d = x / s
        try:
            cf = factor(d)
        except np.linalg.LinAlgError:
            break

        def step(rc):
            r = rp + mul(d * rd - rc / s)
            dy = cho_solve(cf, r)
            dy += cho_solve(cf, r - mul(d * tmul(dy)))
            ds = rd - tmul(dy)
            return (rc - x * ds) / s, dy, ds

        def amax(v, dv):
            neg = dv < 0
            return min(1.0, (-v[neg] / dv[neg]).min()) if neg.any() else 1.0

        dx, dy, ds = step(-x * s)
        ap, ad = amax(x, dx), amax(s, ds)
        sig = ((x + ap * dx) @ (s + ad * ds) / len(x) / mu) ** 3
        dx, dy, ds = step(sig * mu - x * s - dx * ds)
        ap, ad = 0.995 * amax(x, dx), 0.995 * amax(s, ds)
        x, y, s = x + ap * dx, y + ad * dy, s + ad * ds
    _, x, y, s, _ = best
    return x[:n], x[n:n + m] - x[n + m:], y, s[:n], it


def chsh_centre(N, c, s):
    """Average of the best CHSH functionals on the grid: a nearly optimal dual point used as stability centre."""
    a = np.pi * np.arange(N) / N
    ca, sa = np.cos(a), np.sin(a)
    best = []
    for l1 in range(N):
        for l2 in range(l1 + 1, N):
            p = np.hypot(c * (ca[l1] + ca[l2]), s * (sa[l1] + sa[l2]))
            q = np.hypot(c * (ca[l1] - ca[l2]), s * (sa[l1] - sa[l2]))
            best.append(((p + q) / 2, l1, l2))
    best.sort(reverse=True)
    G = c * np.outer(ca, ca) + s * np.outer(sa, sa)
    M = np.zeros((N, N))
    acc = []
    for _, l1, l2 in best[: 6 * N]:
        x, y = G[:, l1] + G[:, l2], G[:, l1] - G[:, l2]
        k1, k2 = np.abs(x).argmax(), np.abs(y).argmax()
        acc.append(((abs(x[k1]) + abs(y[k2])) / 2, k1, k2, l1, l2, np.sign(x[k1]), np.sign(y[k2])))
    top = max(z[0] for z in acc)
    for v, k1, k2, l1, l2, s1, s2 in acc:
        w = np.exp(-(top - v) * 2000.0)
        M[k1, l1] += w * s1 / 2
        M[k1, l2] += w * s1 / 2
        M[k2, l1] += w * s2 / 2
        M[k2, l2] -= w * s2 / 2
    return (M + M.T) / 2


def solve(N, c, s, kmax=3, tol=1e-6, rounds=300, add=None, log=None, tmax=1e9, warm=None, stop_at=None,
          smooth=(0.0, 0.5, 0.8, 0.95)):
    """Returns (W, w, U, V, lower bound within the class).

    warm: (U, V) columns to start from.  stop_at: accept any W below this value."""
    g = make_grid(N, c, s)
    b = g.target(c, s)
    P = patterns(N, kmax)
    PF = P.astype(np.float64)
    add = add or max(200, g.m // 2)
    sq = patterns(N, 1)
    I, J = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    keep = I <= J
    U = np.concatenate([sq[I[keep]], -sq[I[keep]]])
    V = np.concatenate([sq[J[keep]], sq[J[keep]]])
    if warm is not None:
        U, V = np.concatenate([U, warm[0]]), np.concatenate([V, warm[1]])
    seen = set()

    def canon(u, v):
        return (-u).tobytes() + (-v).tobytes() if v[0] < 0 else u.tobytes() + v.tobytes()

    def fresh(U1, V1):
        ok = []
        for i in range(len(U1)):
            key = canon(U1[i], V1[i])
            if key not in seen:
                seen.add(key)
                ok.append(i)
        return ok

    ok = fresh(U, V)
    U, V = U[ok], V[ok]
    A = g.columns(U, V)
    G = c * np.outer(np.cos(np.pi * np.arange(N) / N), np.cos(np.pi * np.arange(N) / N)) \
        + s * np.outer(np.sin(np.pi * np.arange(N) / N), np.sin(np.pi * np.arange(N) / N))
    Mc = chsh_centre(N, c, s)
    Mc = (Mc + g.reflect(g.reflect(Mc).T).T) / 2
    Mc /= np.abs(PF @ Mc).sum(axis=1).max()
    lb = (Mc * G).sum()
    if log:
        log(f"  {len(P)} patterns, {g.m} rows, {A.shape[1]} starting columns, CHSH lower bound {lb:.8f}")
    t0 = time.time()
    viol, hist, cap = 1.0, [], 6
    for r in range(rounds):
        x, z, y, sl, it = ipm(A, b, 1 / g.mult, max(1e-9, min(1e-3, viol * 0.02)))
        W = x.sum() + np.abs(z).sum()
        M = g.full_dual(y)
        newU, newV = [], []
        Mbest = Mc
        for al in smooth:
            Ms = al * Mc + (1 - al) * M
            T = PF @ Ms
            val = np.abs(T).sum(axis=1)
            vm = val.max()
            if al == 0.0:
                viol = max(vm - 1, 1e-9)
            if (Ms * G).sum() / vm > lb:
                lb, Mbest = (Ms * G).sum() / vm, Ms / vm
            order = np.argsort(-val)[: add // (1 if al == 0.0 else 2)]
            order = order[val[order] > 1 - 1e-9]
            U1 = np.where(T[order] >= 0, 1, -1).astype(np.int8)
            V1 = P[order]
            T2 = U1.astype(np.float64) @ Ms               # best reply to u: possibly outside the class
            V2 = np.where(T2 >= 0, 1, -1).astype(np.int8)
            for X, Y in ((U1, V1), (U1, V2)):
                X64 = X.astype(np.float64)
                red = ((X64 @ M) * Y).sum(axis=1) > 1 + 1e-9    # must cut off the current dual point
                newU.append(X[red])
                newV.append(Y[red])
        Mc = Mbest
        if log:
            log(f"  round {r}: W {W:.8f} lower {lb:.8f} viol {viol:.2e} cols {A.shape[1]} ipm {it} "
                f"new {sum(map(len, newU))} t {time.time() - t0:.0f}s")
        hist.append(W)
        stalled = r >= 8 and hist[-7] - W < tol / 10
        if W - lb < tol or stalled or (stop_at and W < stop_at) or time.time() - t0 > tmax:
            break
        if A.shape[1] > cap * g.m and g.m > 100:
            k = np.argsort(sl)[: 2 * cap * g.m // 3]
            cap = min(cap + 1, 12)
            U, V, A = U[k], V[k], A[:, k]
            seen.clear()
            fresh(U, V)
        U1, V1 = np.concatenate(newU), np.concatenate(newV)
        ok = fresh(U1, V1)
        if not ok:
            break
        U = np.concatenate([U, U1[ok]])
        V = np.concatenate([V, V1[ok]])
        A = np.c_[A, g.columns(U1[ok], V1[ok])]
    return W, x, U, V, lb


def sparsify(N, c, s, W, U, V, seed=0):
    """Decomposition of G(c, s) on the given columns, close to a vertex: minimise a slightly perturbed cost, drop
    the tiny weights and correct the others by least squares.  W is the optimum, used to accept a solution."""
    g = make_grid(N, c, s)
    b = g.target(c, s)
    A = g.columns(U, V)
    cost = 1 + 1e-7 * np.random.default_rng(seed).random(A.shape[1])
    x0, _, _, _, _ = ipm(A, b, 1 / g.mult, 1e-13, cost)
    best = None
    for drop in (1e-9, 1e-10, 1e-11, 1e-12, 0.0):
        k = np.flatnonzero(x0 > drop)
        Ak, x = A[:, k], x0[k]
        for refit in range(6):
            r = b - Ak @ x
            score = x.sum() + g.mult @ np.abs(r)
            if best is None or score < best[0]:
                best = (score, x.copy(), k)
            if score < W * (1 + 5e-8):
                return x, U[k], V[k]
            x = np.maximum(0.0, x + np.linalg.lstsq(Ak, r, rcond=1e-10)[0])
    return best[1], U[best[2]], V[best[2]]


def expand(N, c, s, w, U, V):
    """Undo the symmetry reduction: explicit list of (weight, u, v) with v[0] = +1, equal pairs merged."""
    images = list(make_grid(N, c, s).images(U, V))
    acc = {}
    for X, Y in images:
        X, Y = X.astype(np.int8), Y.astype(np.int8)
        for i in range(len(w)):
            u, v = X[i], Y[i]
            if v[0] < 0:
                u, v = -u, -v
            key = (v.tobytes(), u.tobytes())
            acc[key] = acc.get(key, 0.0) + w[i] / len(images)
    return acc
