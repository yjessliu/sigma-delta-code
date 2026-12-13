#!/usr/bin/env python3
"""Supports: the paragraph after Theorem D of the note "varying inputs" (removing the 25 ties: +1e-6 keeps the escape,
with depth 220.2298...; 1e-5, 1e-4, 1e-3 lose it).

Theorem D's escape word: list the 25 ties s = 0, then test exactly whether a small perturbation
of the inputs removes all ties and still ends at a lower turning state of depth >= 220 (so Theorem C
applies with either bit at ties).  Exact rational arithmetic throughout."""
from fractions import Fraction as F
import sys
import os
src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "escape_4_25.txt")
xs = [F(l) for l in open(src).read().split("\n")[1:] if l.strip()]
mu = F(4, 25); eps = 1 - mu; c = 1 + mu

def run(xs, tie=+1):
    w = u = F(0); ties = []
    for n, x in enumerate(xs, 1):
        assert abs(x) <= mu
        s = w + u + x
        if s == 0: ties.append(n)
        q = 1 if s > 0 else (-1 if s < 0 else tie)
        w = w + x - q; u = u + w
    return w, u, ties

w, u, ties = run(xs)
print("original: n =", len(xs), "end =", (w, u), "ties:", len(ties))
print("inputs at tie steps:", sorted(set(str(xs[n-1]) for n in ties)))

def ok_end(w, u, U0=220):
    lhs = 2*mu*U0 - 1 - mu*mu
    phi_ok = lhs > 0 and lhs*lhs > 18*c*(U0+2)
    return (0 <= w < eps and u <= -U0 and phi_ok) or (-eps < w <= 0 and u >= U0 and phi_ok)

# Perturbation: at each tie step move the input by +eta (bit stays +1 since s becomes eta > 0);
# where the input is already +mu, move it by -eta and also... record such cases.
for k in range(3, 9):
    eta = F(1, 10**k)
    ys = list(xs); bad = []
    for n in ties:
        if ys[n-1] + eta <= mu: ys[n-1] += eta
        else: bad.append(n)
    w2, u2, t2 = run(ys, +1); w3, u3, t3 = run(ys, -1)
    print(f"eta=1e-{k}: tie inputs at +mu: {len(bad)}; ties left: {len(t2)} (sign0=+1) {len(t3)} (sign0=-1);"
          f" end = ({float(w2):.6g}, {float(u2):.6f}); turning state depth>=220 with phi>0: {ok_end(w2,u2)};"
          f" max |y-x| = {float(max(abs(a-b) for a,b in zip(xs,ys)))}")
