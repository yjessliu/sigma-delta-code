# Planar map T for the cat matrix with strip partition (cuts u = 0, phi^-2, 2 phi^-2; u(v) = v1 + v2/phi).
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
phi = (1 + 5 ** .5) / 2; M = np.array([[2, 1], [1, 1]])
cuts = [0, phi ** -2, 2 * phi ** -2]; tau = [np.array(t) for t in ([1, 0], [0, 0], [-1, 0], [-2, -1])]
u = lambda v: v[0] + v[1] / phi; s = lambda v: v[0] - phi * v[1]
def T(v):
    j = int(np.searchsorted(cuts, u(v), side="right")); return M @ v + tau[j]
rng = np.random.default_rng(1); pts = []
for start in range(40):
    v = rng.uniform(-0.5, 0.5, 2)
    for n in range(60000):
        v = T(v)
        if abs(v).max() > 50: break
        if n > 100: pts.append(v.copy())
P = np.array(pts); U = P[:, 0] + P[:, 1] / phi; S = P[:, 0] - phi * P[:, 1]
print("n", len(P), "u range", U.min(), U.max(), "s range", S.min(), S.max())
for name, m in (("X2 (u<0)", U < 0), ("X1 (u>=0)", U >= 0)):
    ss = np.sort(S[m]); g = np.diff(ss); idx = np.argsort(g)[::-1][:8]
    print(name, "s in [%.4f,%.4f]" % (ss[0], ss[-1]), "largest gaps:", [(round(ss[i], 4), round(ss[i + 1], 4)) for i in sorted(idx)])
fig, ax = plt.subplots(1, 2, figsize=(12, 6))
ax[0].plot(P[:, 0], P[:, 1], ',k'); ax[0].set_aspect('equal'); ax[0].set_title("orbit, standard coords")
ax[1].plot(U, S, ',k'); ax[1].set_title("eigen-coords (u, s)"); ax[1].set_xlabel("u"); ax[1].set_ylabel("s")
plt.savefig(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", "..", "figs", "cat_tile.png"), dpi=150)
