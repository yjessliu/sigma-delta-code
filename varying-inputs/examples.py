"""Supports: the worked examples of the note "varying inputs": Example (orbits from the zero state), the drift example,
the two P_16 vertex images worked by hand, Theorem D's word statistics (617 inputs, 25 ties, largest jump 8/25,
end state, phi(220) check, continuation turning values), Example (pump at mu = 1/2 from (0,100)), the pump orbit of
the Figure (from (0,8)), the ramped-pump example (mu = 1/5, delta = 1/50), the oversampling numbers 336 pi, 6 pi,
12.5 pi, 40 pi, the constants 3/128 and delta(1/2) = 1/672, the mu = 0.8 example of Theorem A, and the corner start
(3,1) of the remark on the constants.  Exact rational arithmetic except for square roots and pi.
Usage: examples.py   (reads escape_4_25.txt from this folder)"""
from fractions import Fraction as F
from math import sqrt, pi, ceil, log10
import sys

def step(w, u, x, tie=+1):
    s = w + u + x
    q = 1 if s > 0 else (-1 if s < 0 else tie)
    w2 = w + x - q
    return w2, u + w2, q, s

def pump_x(w, u, mu):
    if w < 0: return -mu
    if w > 0: return mu
    return -mu if u > 0 else mu

def pump_turns(w, u, mu, nturns, record=None):
    """pump rule; returns turning values (u at first state where w changes sign class)."""
    turns = []
    sgn_prev = None  # +1 if w>0 region (rising u), -1 if w<0
    while len(turns) < nturns:
        x = pump_x(w, u, mu)
        w, u, q, s = step(w, u, x)
        if record is not None: record.append((w, u))
        if w < 0: cur = -1
        elif w > 0: cur = 1
        else: cur = 0
        if sgn_prev == -1 and w >= 0: turns.append(u); sgn_prev = 1; continue
        if sgn_prev == 1 and w <= 0: turns.append(u); sgn_prev = -1; continue
        if cur != 0: sgn_prev = cur
    return turns

def ramp_turns(w, u, mu, d, nturns):
    """ramped pump from an upper turning state entered with previous input +mu."""
    turns = []; prev = mu; direction = -1; sgn_prev = None
    while len(turns) < nturns:
        target = -mu if direction < 0 else mu
        x = max(prev - d, target) if direction < 0 else min(prev + d, target)
        w, u, q, s = step(w, u, x); prev = x
        cur = -1 if w < 0 else (1 if w > 0 else 0)
        if sgn_prev == -1 and w >= 0:
            turns.append(u); direction = +1; sgn_prev = 1; continue
        if sgn_prev == 1 and w <= 0:
            turns.append(u); direction = -1; sgn_prev = -1; continue
        if cur != 0: sgn_prev = cur
    return turns

out = []
def P(*a):
    s = " ".join(str(x) for x in a); out.append(s); print(s)

# 1. escape word
import os
WORD = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'escape_4_25.txt')
xs = [F(l.strip()) for l in open(WORD) if l.strip() and not l.startswith('#')]
w = u = F(0); ties = 0; maxjump = F(0)
for i, x in enumerate(xs):
    w, u, q, s = step(w, u, x)
    if s == 0: ties += 1
    if i: maxjump = max(maxjump, abs(x - xs[i-1]))
P("word: n =", len(xs), "max|x| =", max(abs(x) for x in xs), "all mult of 1/100:",
  all((x*100).denominator == 1 for x in xs), "end =", (w, u), "=", float(u), "ties =", ties, "maxjump =", maxjump)
mu = F(4, 25); c = 1 + mu; U0 = 220
lhs = (2*mu*U0 - 1 - mu**2)**2; rhs = 18*c*(U0 + 2)
P("phi check:", float(lhs), ">", float(rhs), lhs > rhs, " phi(220) =", 2*.16*220 - 3*sqrt(2*1.16*222) - 1 - .16**2)
P("9c/(2mu^2) =", float(9*c/(2*mu**2)), " 16/mu^2 =", float(16/mu**2))
P("continuation turning values:", [float(t) for t in pump_turns(w, u, mu, 5)])
# 2. pump example mu=1/2 from (0,100)
mu = F(1, 2)
P("pump (0,100):", [float(t) for t in pump_turns(F(0), F(100), mu, 3)])
G = lambda U, m: (1+m)/(1-m)*U - 3/(1-m)*sqrt(2*(1+m)*(U+2)) - (1+m)*m/(1-m) - 1
P("G(100) at 1/2 =", G(100, .5), " G(8) =", G(8, .5))
phi = lambda U, m: 2*m*U - 3*sqrt(2*(1+m)*(U+2)) - 1 - m*m
lo, hi = 8.0, 1000.0
for _ in range(100):
    mid = (lo+hi)/2
    if phi(mid, .5) > 0: hi = mid
    else: lo = mid
P("phi root at mu=1/2:", hi)
rec = [(F(0), F(8))]
tv = pump_turns(F(0), F(8), mu, 3, rec)
P("pump (0,8) turning values:", [float(t) for t in tv], "steps:", len(rec)-1)
P("orbit points:", " ".join(f"({float(a):g},{float(b):g})" for a, b in rec))
# 3. ramp example
mu = F(1, 5); d = F(1, 50); T = ceil(2*mu/d) - 1
P("ramp T =", T, "turns:", [round(float(t), 4) for t in ramp_turns(F(0), F(2000), mu, d, 3)])
m = .2; GT = (1+m)/(1-m)*(2000 - m*T*(T+3) - m) - 3/(1-m)*sqrt(2*(1+m)*(2000+2+m*T)) - 1
P("G_T(2000) =", GT, " (T+2)^2+8 =", (T+2)**2+8)
# 4. lambda thresholds
for m, dd in [(0.3, 0.05), (0.5, 0.04), (0.8, 0.02)]:
    P("lambda", m, dd, "=", m*pi/dd, "=", m/dd, "pi")
P("336 pi =", 84*pi*.5/.125)
# 5. constants
P("3/128 =", 3/128, " 128/3 =", 128/3, " 12/512 =", F(12, 512))
P("delta(1/2) =", F(1, 2)**3/84, " T =", ceil(2*F(1, 2)*672) - 1, " (T+2)^2+8 =", (673)**2+8, " u bound =", 9/(2*.5)+.75)
P("mu=0.8: delta =", .2**3/84, "runs", 6/.2, "u", 9/(2*.2)+.75)
P("curve end 0.9797: log10 delta =", 3*log10(1-0.9797) - log10(84))
# 6. examples
w, u, q, s = step(F(0), F(0), F(1, 2)); w2, u2, q2, s2 = step(w, u, F(1, 2))
P("x=1/2:", (w, u, q, s), (w2, u2, q2, s2))
st = (F(0), F(0)); cyc = []
for _ in range(4):
    a, b, q, s = step(st[0], st[1], F(0)); st = (a, b); cyc.append((a, b, q))
P("x=0 cycle:", cyc)
a, b, q, s = step(F(0), F(10), F(-1, 2)); cc = F(3, 2)
P("drift ex:", s, (a, b), F(10), b + a*a/(2*cc) - a/2)
A1 = (F(-62, 25), F(-1)); x = F(-2, 25)
a, b, q, s = step(*A1, x); a2, b2, q2, s2 = step(a, b, x)
P("P16:", s, (a, b), s2, (a2, b2))
# corner start (3,1) constant input mu: max u
for m in [F(1, 2), F(4, 5), F(19, 20), F(3, 10), F(7, 10)]:
    w, u = F(3), F(1); mx = u
    for _ in range(int(20/(1-m))):
        w, u, q, s = step(w, u, m); mx = max(mx, abs(u))
    P("corner (3,1) const", m, ": max|u| =", float(mx), " 9/(2eps)-1/2 =", float(9/(2*(1-m)) - F(1, 2)))
