# GT encoder orbit in eigen-coordinates (u unstable, s stable); hull of boundary via binning.
import numpy as np, sys, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
phi = (1 + 5 ** .5) / 2
e1, e2 = (float(sys.argv[1]), float(sys.argv[2])) if len(sys.argv) > 2 else (1.4, 0.8)
N = 4_000_000; P = np.empty((N, 2)); v1, v2 = 0.3, 0.2
for n in range(N):
    i = 1 if e1 * v1 + e2 * v2 >= 1 else 0
    v1, v2 = v1 + v2 - i, v1; P[n] = (v1, v2)
P = P[100:]; U = P[:, 0] + P[:, 1] / phi; S = P[:, 0] - phi * P[:, 1]
fig, ax = plt.subplots(figsize=(8, 6)); ax.plot(U[::2], S[::2], ',k')
# cut line in (u,s): v1 = (u*phi + s/phi)/(phi+1/phi)... solve numerically
uu = np.linspace(U.min(), U.max(), 100)
# v = a*(phi,1)+b*(-1/phi,1): u(v), s(v) linear; build matrix
A = np.array([[1, 1 / phi], [1, -phi]]); Ainv = np.linalg.inv(A)
for t in np.linspace(-3, 3, 2): pass
ss_ = []
for uval in uu:
    # find s with eta.(Ainv @ (u,s)) = 1
    a = np.array([e1, e2]) @ Ainv; ss_.append((1 - a[0] * uval) / a[1])
ax.plot(uu, ss_, 'r-', lw=.6); ax.set_ylim(S.min() - .1, S.max() + .1)
ax.set_xlabel("u"); ax.set_ylabel("s"); ax.set_title(f"GT encoder eta=({e1},{e2}) in eigen-coords")
plt.savefig(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", "..", "figs", f"encoder_{e1}_{e2}.png"), dpi=170)
np.save(f"enc_{e1}_{e2}.npy", np.c_[U, S])
print("u", U.min(), U.max(), "s", S.min(), S.max())
