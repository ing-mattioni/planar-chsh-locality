# Reduces the grid certificates to vertex solutions with few terms (floating point; the result is accepted only
# if it passes the exact check of verify.py, otherwise the file is left unchanged).
# usage: python -I compress_grid_certificates.py [processes=6] [file name ...]
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import glob
import json
import sys
import time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import linprog
import gridlp
import verify
from make_grid_certificates import DEN, code

CERT = os.path.join(HERE, "..", "certificates")


def orbits(N, c, s, pairs):
    """One representative (u, v) for each orbit of the symmetry group."""
    U = np.array([u for u, _ in pairs], dtype=np.int8)
    V = np.array([v for _, v in pairs], dtype=np.int8)
    best = [None] * len(pairs)
    for X, Y in gridlp.make_grid(N, c, s).images(U, V):
        X, Y = X.astype(np.int8), Y.astype(np.int8)
        sg = Y[:, :1]
        X, Y = X * sg, Y * sg
        for i in range(len(pairs)):
            key = Y[i].tobytes() + X[i].tobytes()
            if best[i] is None or key < best[i]:
                best[i] = key
    keys = sorted(set(best))
    arr = np.frombuffer(b"".join(keys), dtype=np.int8).reshape(len(keys), 2 * N)
    return arr[:, N:], arr[:, :N]


def run(name):
    t0 = time.time()
    path = os.path.join(CERT, name)
    cert = verify.load(name)
    N, den, cq, sq, rows = verify.decode_grid(cert)
    c, s = float(cq), float(sq)
    pairs = [(verify.signs(u, N), verify.signs(e["y"], N)) for e in cert["bob"] for _, u in e["t"]]
    U, V = orbits(N, c, s, pairs)
    g = gridlp.make_grid(N, c, s)
    A, b = g.columns(U, V), g.target(c, s)
    cost = 1 + 1e-6 * np.random.default_rng(0).random(len(U))
    res = linprog(cost, A_eq=A, b_eq=b, bounds=(0, None), method="highs-ipm")
    msg = f"{name}: {len(pairs)} terms, {len(U)} orbits"
    if res.x is not None:
        k = np.flatnonzero(res.x > 1e-11)
        x, Ak = res.x[k], A[:, k]
        for _ in range(3):
            x = np.maximum(0.0, x + np.linalg.lstsq(Ak, b - Ak @ x, rcond=1e-12)[0])
        bob = {}
        for (y, u), z in gridlp.expand(N, c, s, x, U[k], V[k]).items():
            z = round(z * DEN)
            if z > 0:
                bob.setdefault(y, []).append([z, code(np.frombuffer(u, dtype=np.int8))])
        new = {"N": N, "c": cert["c"], "s": cert["s"], "den": DEN,
               "bob": [{"y": code(np.frombuffer(y, dtype=np.int8)), "p": sum(t[0] for t in ts), "t": ts}
                       for y, ts in bob.items()]}
        ok, info = verify.check_grid(*verify.decode_grid(new))
        n = sum(len(e["t"]) for e in new["bob"])
        if ok and n < len(pairs):
            with open(path, "w", encoding="utf-8", newline="\n") as f:
                json.dump(new, f, separators=(",", ":"))
            print(f"{msg} -> {len(k)} orbits, {n} terms, {len(bob)} Bob vectors, {info}  {time.time() - t0:.0f} s", flush=True)
            return
        msg += f" ({info})"
    print(f"{msg}: unchanged ({res.message})", flush=True)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    names = sys.argv[2:] or sorted(os.path.basename(f) for f in glob.glob(os.path.join(CERT, "grid_N*_*.json")))
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as pool:
        pool.map(run, names, chunksize=1)
