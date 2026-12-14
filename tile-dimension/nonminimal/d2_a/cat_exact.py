# Exact computations for the cat-map strip example (Theorem C1).
# Eigen-coordinates: u(v) = v1 + v2/phi (u o M = phi^2 u), s(v) = v1 - phi v2 (s o M = phi^-2 s), M = [[2,1],[1,1]].
# Branches by u: j=0: u<0, tau=e1; j=1: [0,phi^-2), tau=0; j=2: [phi^-2, 2phi^-2), tau=-e1; j=3: u>=2phi^-2, tau=(-2,-1).
# Fibres: F1 over X1=[0,1), F2 over X2=[-1/phi,0):
#   F1 = mu F1 ∪ (mu F1 - 1) ∪ (mu F2 + 1),  F2 = (mu F1 - phi^-2) ∪ (mu F2 + 1),  mu = phi^-2.
from qsqrt5 import *; from fractions import Fraction as F
import itertools, sympy
mu = IPHI * IPHI; LAM = PHI * PHI
uf = lambda z: Q5(z[0]) + Q5(z[1]) / PHI; sf = lambda z: Q5(z[0]) - PHI * Q5(z[1])
TAU = [(1, 0), (0, 0), (-1, 0), (-2, -1)]; CUTS = [Q5(0), mu, 2 * mu]
X = {1: (Q5(0), Q5(1)), 2: (-IPHI, Q5(0))}
def branch(u):  # u a Q5 inside an open cell
    return sum(1 for c in CUTS if u >= c)
def cell(u): return 2 if u < 0 else 1
GIFS = {1: [(1, Q5(0)), (1, Q5(-1)), (2, Q5(1))], 2: [(1, -mu), (2, Q5(1))]}  # (source b, translation)
HULL = {1: (-PHI, PHI), 2: (Q5(-1), PHI)}
# check hull invariance
for a in (1, 2):
    for (b, t) in GIFS[a]:
        lo, hi = mu * HULL[b][0] + t, mu * HULL[b][1] + t
        assert lo >= HULL[a][0] and hi <= HULL[a][1], (a, b)
print("hull bounds verified")
# ---- (1) exact outer cover of F_b at level n and area bound
def cover(n):
    cur = {b: [HULL[b]] for b in (1, 2)}
    for _ in range(n):
        cur = {a: [(mu * lo + t, mu * hi + t) for (b, t) in GIFS[a] for (lo, hi) in cur[b]] for a in (1, 2)}
    return cur
def ulen(iv):
    import functools; iv = sorted(iv, key=functools.cmp_to_key(lambda p, q: (p[0] - q[0]).sign())); tot = Q5(0); a, b = iv[0]
    for lo, hi in iv[1:]:
        if lo > b: tot = tot + (b - a); a, b = lo, hi
        elif hi > b: b = hi
    return tot + (b - a)
for n in (2, 3, 4):
    cv = cover(n); l1, l2 = ulen(cv[1]), ulen(cv[2])
    area_us = Q5(1) * l1 + IPHI * l2           # |X1| = 1, |X2| = 1/phi
    area_std = area_us / SQ5                   # |det (u,s)| = sqrt5
    print(f"level {n}: len cover F1 = {float(l1):.5f}, F2 = {float(l2):.5f}; area(K) <= {area_std} = {float(area_std):.5f}; < 2: {area_std < 2}")
