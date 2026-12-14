# Orbit of GT's golden ratio encoder T_eta (GT20 §7.1): v -> Lv - i e1, i = 1 iff eta.v >= 1.
import numpy as np, sys, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
eta = np.array([float(a) for a in sys.argv[1:3]]) if len(sys.argv) > 2 else np.array([1.4, 0.8])
N = 400000
v = np.array([0.3, 0.2]); pts = np.empty((N, 2))
for n in range(N):
    i = 1 if eta @ v >= 1 else 0
    v = np.array([v[0] + v[1] - i, v[0]]); pts[n] = v
pts = pts[1000:]
print("bbox", pts.min(0), pts.max(0))
plt.figure(figsize=(6, 6)); plt.plot(pts[:, 0], pts[:, 1], ',k')
xs = np.linspace(-0.5, 2, 2); plt.plot(xs, (1 - eta[0] * xs) / eta[1], 'r-', lw=0.5)
plt.gca().set_aspect('equal'); plt.title(f"eta={eta}")
plt.savefig(f"../orbit_eta_{eta[0]}_{eta[1]}.png", dpi=150)
