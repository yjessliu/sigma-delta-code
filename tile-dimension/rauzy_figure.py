#!/usr/bin/env python3
"""Picture (not a proof) of the tribonacci window R = {sum_k e_k b^k : e in {0,1}^N, no factor 111},
b = complex root of x^3 - x^2 - x - 1 with Im b > 0. Points: all no-111 words of length n.
Colour = first digit: dark = 0 (the piece bR), light = first digit 1.
Usage: python3 rauzy_figure.py   -> ../figs/tribonacci_window.png  (about 3 s)"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt, os
r = np.roots([1, -1, -1, -1]); b = [z for z in r if z.imag > 1e-9][0]
n = 22
# words as arrays built level by level, state = number of trailing 1s
pts = {0: np.array([0j])}; st = {0: np.array([0])}; first = np.array([0])
P = np.array([0j]); S = np.array([0]); F = np.array([-1])
for k in range(n):
    p0, s0, f0 = P, np.zeros_like(S), np.where(F < 0, 0, F)                 # append 0
    ok = S < 2
    p1, s1 = P[ok] + b**k, S[ok] + 1                                         # append 1
    f1 = np.where(F[ok] < 0, 1, F[ok])
    P = np.concatenate([p0, p1]); S = np.concatenate([s0, s1]); F = np.concatenate([f0, f1])
# colour by first digit and second digit: 0..., 10..., 11...
fig, ax = plt.subplots(figsize=(6, 5))
ax.scatter(P.real, P.imag, s=0.05, c=np.where(F == 0, 0.25, 0.75), cmap="gray", vmin=0, vmax=1, linewidths=0)
ax.set_aspect("equal"); ax.set_xlabel("Re"); ax.set_ylabel("Im")
ax.set_title("tribonacci window (no-111 digit sums), %d points" % len(P), fontsize=9)
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figs", "tribonacci_window.png")
plt.savefig(out, dpi=200, bbox_inches="tight"); print("wrote", out, len(P))
