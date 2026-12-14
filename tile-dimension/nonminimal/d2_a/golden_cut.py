# Example G with moved threshold: T(v) = Lv - i e1, i = 1 iff u(v) >= c, L = [[1,1],[1,0]], u(v) = v1 + v2/phi.
import numpy as np, sys, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
phi = (1 + 5 ** .5) / 2; c = float(sys.argv[1]) if len(sys.argv) > 1 else 0.7
u = lambda x, y: x + y / phi; s = lambda x, y: x - phi * y
# work directly in eigen-coords: u -> phi u - i, s -> -s/phi - i*s(e1) with s(e1) = 1
N = 3_000_000; U = np.empty(N); S = np.empty(N); uu, ss = 0.3, 0.1
for n in range(N):
    i = 1 if uu >= c else 0
    uu = phi * uu - i; ss = -ss / phi - i
    U[n] = uu; S[n] = ss
U, S = U[100:], S[100:]
print("c", c, "u range", U.min(), U.max(), "s range", S.min(), S.max())
bins = np.linspace(U.min(), U.max(), 801); idx = np.digitize(U, bins)
lo = np.array([S[idx == k].min() if np.any(idx == k) else np.nan for k in range(1, 801)])
hi = np.array([S[idx == k].max() if np.any(idx == k) else np.nan for k in range(1, 801)])
jl = np.sum(np.abs(np.diff(lo)) > 1e-3); jh = np.sum(np.abs(np.diff(hi)) > 1e-3)
print("bins with jump in lower/upper boundary (>1e-3):", jl, jh)
plt.figure(figsize=(7, 5)); plt.plot(U[::3], S[::3], ',k'); plt.axvline(c, color='r', lw=.5)
plt.title(f"golden mean, cut u = {c}"); plt.xlabel("u"); plt.ylabel("s")
plt.savefig(f"../golden_cut_{c}.png", dpi=160)
