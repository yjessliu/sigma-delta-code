#!/usr/bin/env python3
"""Supports: the comparison with Yilmaz's theorem in the note "varying inputs" (gamma = 1 admits amplitude <= 1/9).

Admissible amplitude for gamma = 1 in the restatement of Yilmaz (2002) by Bandklayder-Ward (arXiv 1111.0607,
Proposition 'Yilmaz', source lines 303-313):  |f_n| <= alpha < 1,
   C >= 2(1+alpha)/(1-alpha),
   (1+alpha)/(C-(1+alpha)) <= gamma <= (sqrt(2C(1-alpha)(1+alpha)) - (1+alpha)) / (C alpha + sqrt(C(1-alpha)(1+alpha)/2)).
Map: q_n = Q(u_{n-1} + gamma v_{n-1}) (input NOT inside the sign), u = first sum, v = second sum.
Derivation (gamma = 1).  Put s = sqrt(C(1-alpha^2)/2), so sqrt(2C(1-alpha^2)) = 2s.  Upper condition 1 <= (2s-(1+a))/(Ca+s)
  <=> s >= C a + 1 + a  <=> C(1-a^2)/2 >= (C a + 1 + a)^2  (both sides >= 0)
  <=> a^2 C^2 + (1+a)(2a - (1-a)/2) C + (1+a)^2 <= 0.
A positive C exists iff the linear coefficient is negative and the discriminant is >= 0:
  (1+a)^2 [ (2a-(1-a)/2)^2 - 4a^2 ] >= 0  and 2a < (1-a)/2  <=>  (1-a)/2 - 2a >= 2a  <=>  a <= 1/9.
At a = 1/9 the double root is C = 10; lower gamma bound (1+a)/(C-1-a) = 1/8 <= 1; C >= 2(1+a)/(1-a) = 5/2. Checked below
exactly and by a fine scan."""
from fractions import Fraction as F
import math, random

def admissible(a, C, g=1.0):
    if C < 2*(1+a)/(1-a): return False
    lo = (1+a)/(C-(1+a))
    hi = (math.sqrt(2*C*(1-a)*(1+a)) - (1+a)) / (C*a + math.sqrt(C*(1-a)*(1+a)/2))
    return lo <= g + 1e-15 and g <= hi + 1e-12

# exact check at a = 1/9, C = 10: s = sqrt(10*(80/81)/2) = 20/9 exactly
a = F(1, 9); C = F(10); s2 = C*(1-a*a)/2
assert s2 == F(400, 81); s = F(20, 9)
hi = (2*s - (1+a)) / (C*a + s); lo = (1+a)/(C-(1+a))
print("a=1/9, C=10: gamma range [", lo, ",", hi, "]  (exact); C_min =", 2*(1+a)/(1-a))
# for a > 1/9 no C works: scan
best = 0
for i in range(1, 20000):
    aa = i/100000
    ok = any(admissible(aa, CC) for CC in [x/100 for x in range(1, 20001)])
    if ok: best = aa
    else: break
print("largest alpha on the 1e-5 grid admitting gamma = 1 (C scanned 0.01..200):", best, " (1/9 =", 1/9, ")")

# sanity check of the reading: R = {B2(u) <= v <= B1(u)} is invariant for the input-free rule at a=1/9, C=10, gamma=1
dH, dL = 1+1/9, 1-1/9; C = 10.0
def B1(u): return (-u*u/(2*dH) if u <= 0 else -u*u/(2*dL)) + u/2 + C
def B2(u): return (u*u/(2*dL) if u <= 0 else u*u/(2*dH)) + u/2 - C
u0 = math.sqrt(2*C*dH*dL)
random.seed(1); worst = 1e9; N = 300000
for _ in range(N):
    u = random.uniform(-u0, u0); lo_, hi_ = B2(u), B1(u)
    if lo_ > hi_: continue
    v = random.uniform(lo_, hi_); f = random.uniform(-1/9, 1/9)
    q = 1 if u + v >= 0 else -1
    u1 = u + f - q; v1 = v + u1
    worst = min(worst, B1(u1) - v1, v1 - B2(u1))
print("sampled", N, "points of R: min margin of the image inside R =", worst, "(>= 0 up to rounding means invariant)")
