#!/usr/bin/env python3
"""Supports: Proposition (an invariant 16-gon, P_16) of the note "varying inputs": P_16 is invariant for amplitude 2/25.

Exact (rational arithmetic) check that a convex polygon P is invariant for the greedy
second-order sigma-delta map for EVERY input value x in [-mu, mu].

Map: s = w+u+x, q = +1 if s >= 0 else -1, w' = w + x - q, u' = u + w'.

Proof logic (the polygon lemma of the note). The prism K = P x [-mu,mu] is convex. The two closed pieces
K+ = K ∩ {w+u+x >= 0} and K- = K ∩ {w+u+x <= 0} are convex polytopes whose vertices are
  (a) vertices of K on the right side of the plane, and
  (b) points where an edge of K crosses the plane w+u+x = 0.
On K+ the map is the affine map A+(w,u,x) = (w+x-1, u+w+x-1); on K- it is A-(w,u,x) = (w+x+1, u+w+x+1).
An affine image of a polytope is the convex hull of the images of its vertices, and P is convex,
so A±(K±) ⊂ P  iff  every vertex image lies in P.   Checking BOTH bits on the plane s = 0 makes the
result independent of the convention for sign(0).

Usage: verify_invariant.py MU "w1,u1 w2,u2 ..."   [table]
(rationals like -77/25; vertices in counter-clockwise order; "table" prints every vertex image)
"""
import sys
from fractions import Fraction as Fr

def cross(o, a, b):
    return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])

def verify(mu, P, verbose=True, table=False):
    n = len(P)
    assert mu > 0 and n >= 3
    # 1. strictly convex, counter-clockwise
    for i in range(n):
        assert cross(P[i], P[(i+1) % n], P[(i+2) % n]) > 0, ("not strictly convex ccw at", i)
    inside = lambda p: all(cross(P[i], P[(i+1) % n], p) >= 0 for i in range(n))
    slack = lambda p: min(cross(P[i], P[(i+1) % n], p) for i in range(n))
    # 2. contains the origin
    assert inside((Fr(0), Fr(0))), "origin not in P"
    # 3. vertices and edges of the prism
    V = [(p[0], p[1], x) for p in P for x in (-mu, mu)]
    E = []
    for i in range(n):
        a, b = P[i], P[(i+1) % n]
        E.append(((a[0], a[1], -mu), (b[0], b[1], -mu)))
        E.append(((a[0], a[1], mu), (b[0], b[1], mu)))
        E.append(((a[0], a[1], -mu), (a[0], a[1], mu)))
    g = lambda v: v[0] + v[1] + v[2]
    plus, minus = [], []          # vertices of K+ and K-
    for v in V:
        if g(v) >= 0: plus.append(v)
        if g(v) <= 0: minus.append(v)
    for a, b in E:
        ga, gb = g(a), g(b)
        if ga * gb < 0:
            t = ga / (ga - gb)
            c = tuple(a[k] + t*(b[k]-a[k]) for k in range(3))
            assert g(c) == 0
            plus.append(c); minus.append(c)
    worst = None; count = 0
    for verts, q in ((plus, 1), (minus, -1)):
        for v in verts:
            w = v[0] + v[2] - q
            img = (w, v[1] + w)
            count += 1
            assert inside(img), ("image leaves P", v, q, img)
            s = slack(img)
            if table:
                kind = "prism vertex" if v[2] in (-mu, mu) and (v[0], v[1]) in P else "edge cut   "
                print(f"  {kind}  (w,u,x)=({v[0]}, {v[1]}, {v[2]})  s={g(v)}  bit={q:+d}  image=({img[0]}, {img[1]})"
                      + ("  [on boundary of P]" if s == 0 else ""))
            worst = s if worst is None else min(worst, s)
    if verbose:
        print("OK: P (", n, "vertices ) is convex, contains 0, and all", count,
              "vertex images lie in P for mu =", mu)
        print("   max |u| on P =", max(abs(p[1]) for p in P), "  max |w| on P =", max(abs(p[0]) for p in P))
        print("   tight images (on the boundary of P):", "yes" if worst == 0 else "no")
    return True

if __name__ == "__main__":
    mu = Fr(sys.argv[1])
    P = [tuple(Fr(c) for c in t.split(",")) for t in sys.argv[2].split()]
    verify(mu, P, table=(len(sys.argv) > 3 and sys.argv[3] == "table"))
