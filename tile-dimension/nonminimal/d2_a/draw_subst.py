# Orbit picture of the planar strip map built from a 2-letter substitution (eigen-coordinates).
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from subst_tile import build
sub = (sys.argv[1], sys.argv[2]); S = build(sub)
M = np.array(S["M"], float); br = [(float(a), float(b), np.array(t, float)) for (a, b, t, _, _) in S["br"]]
uu = np.array([float(x) for x in S["u"]]); ss = np.array([float(x) for x in S["s"]])
cuts = np.array([b[0] for b in br[1:]])
rng = np.random.default_rng(0); U = []; Sv = []
B = np.vstack([uu, ss]); Binv = np.linalg.inv(B)
for start in range(30):
    x = np.array([rng.uniform(float(S["X"][2][0]), float(S["X"][1][1])), 0.0])  # (u, s)
    for n in range(80000):
        j = int(np.searchsorted(cuts, x[0], side="right")); t = br[j][2]
        x = np.array([float(S["lam"]) * x[0] + uu @ t, float(S["mu"]) * x[1] + ss @ t])
        if n > 50: U.append(x[0]); Sv.append(x[1])
plt.figure(figsize=(7, 6)); plt.plot(U, Sv, ',k'); plt.xlabel("u (unstable)"); plt.ylabel("s (stable)")
for c in cuts: plt.axvline(c, color='r', lw=.4)
plt.title(f"tile of the strip map from {sub[0]}/{sub[1]}, L = {S['M']}")
plt.savefig(f"../tile_{sub[0]}_{sub[1]}.png", dpi=150); print("ok", len(U))
