import sys, time, numpy as np
sys.path.insert(0, ".")
from cg import all_signs, local_value
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
K = int(sys.argv[1]); U = all_signs(K)
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
cases = [("grid", np.pi*np.arange(K)/K, np.pi*np.arange(K)/K), ("grid+half", np.pi*np.arange(K)/K, np.pi*(np.arange(K)+0.5)/K)]
for t in range(2):
    cases.append((f"random{t}", np.sort(rng.uniform(0, np.pi, K)), np.sort(rng.uniform(0, np.pi, K))))
for name, al, be in cases:
    for phideg in (22.5, 17.0, 33.0):
        phi = np.deg2rad(phideg); c, s = np.cos(phi), np.sin(phi)
        C = c*np.outer(np.cos(al), np.cos(be)) + s*np.outer(np.sin(al), np.sin(be))
        t0 = time.time(); val, y, it = local_value(C, U)
        print(f"K={K} {name} phi={phideg}: local value {val:.9f} (iters {it}, {time.time()-t0:.0f}s)", flush=True)
