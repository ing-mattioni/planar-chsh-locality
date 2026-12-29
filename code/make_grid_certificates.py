# Generator of the grid certificates (floating point; the certificates are checked exactly by verify.py).
# usage: python -I make_grid_certificates.py [N=64] [processes=10] [output directory] [direction indices ...]
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
import sys
import time
from fractions import Fraction as Fr
from math import floor
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import gridlp
import verify

DEN = 10 ** 13
CD = 10 ** 9
STEP, COUNT = 1.5, 30                      # directions 1.5, 3, ..., 45 degrees


def code(v):
    return [int(v[0])] + [int(p) for p in np.flatnonzero(v[1:] != v[:-1]) + 1]


def certificate(N, phi, diag, W, U, V):
    """Rational certificate for (1 - margin)/W (cos phi, sin phi); the margin grows until the exact check passes."""
    for margin in (2e-7, 1e-6, 1e-5, 1e-4):
        f = (1 - margin) / W
        c = floor(f * np.cos(phi) * CD)
        s = c if diag else floor(f * np.sin(phi) * CD)
        w1, U1, V1 = gridlp.sparsify(N, c / CD, s / CD, 1 - margin, U, V)
        bob = {}
        for (y, u), z in gridlp.expand(N, c / CD, s / CD, w1, U1, V1).items():
            z = round(z * DEN)
            if z > 0:
                bob.setdefault(y, []).append([z, code(np.frombuffer(u, dtype=np.int8))])
        cert = {"N": N, "c": str(Fr(c, CD)), "s": str(Fr(s, CD)), "den": DEN,
                "bob": [{"y": code(np.frombuffer(y, dtype=np.int8)), "p": sum(t[0] for t in ts), "t": ts}
                        for y, ts in bob.items()]}
        ok, info = verify.check_grid(*verify.decode_grid(cert))
        if ok:
            return cert, margin, info
    raise RuntimeError("no margin accepted: " + info)


def run(job):
    N, chunk, out = job
    warm, lines = None, []
    for t in chunk:
        t0 = time.time()
        phi = np.deg2rad(STEP * t)
        c, s = np.cos(phi), np.sin(phi)
        if t == COUNT:
            s, warm = c, None                       # exact diagonal: the larger symmetry group is used
        kmax = 3
        W, x, U, V, lb = gridlp.solve(N, c, s, kmax=kmax, warm=warm)
        if W > 1.0005:
            kmax = 5
            W, x, U, V, lb = gridlp.solve(N, c, s, kmax=kmax, warm=(U, V))
        k = x > 1e-7
        warm = (U[k], V[k])
        cert, margin, info = certificate(N, phi, t == COUNT, W, U, V)
        name = f"grid_N{N}_{t:02d}.json"
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as f:
            json.dump(cert, f, separators=(",", ":"))
        ych = max(len(changes(e["y"], N)) for e in cert["bob"])
        line = (f"{name} phi {STEP * t:5.1f}  W {W:.9f}  lower bound in class {lb:.9f}  kmax {kmax}  "
                f"most changes in a Bob vector {ych}  margin {margin:.0e}  {info}  {time.time() - t0:.0f} s")
        print(line, flush=True)
        lines.append(line)
    return lines


def changes(y, N):
    """Sign changes per half-turn: those stored plus the wrap (v_N = -v_0), present iff the stored number is even."""
    ch = y[1:]
    return ch if len(ch) % 2 else ch + [N]


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 64
    procs = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    out = sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, "..", "certificates")
    t0 = time.time()
    todo = [int(z) for z in sys.argv[4:]] or list(range(1, COUNT + 1))
    chunks = np.array_split(todo, procs)
    jobs = [(N, [int(t) for t in ch], out) for ch in chunks if len(ch)]
    with Pool(len(jobs)) as pool:
        res = pool.map(run, jobs, chunksize=1)
    print(f"total time {time.time() - t0:.0f} s")
