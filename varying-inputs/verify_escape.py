#!/usr/bin/env python3
"""Supports: Theorem D of the note "varying inputs" (the 617-input escape word at mu = 4/25).

Exact check (rational arithmetic) of an explicit escaping input word.
Reads a file of inputs (one fraction per line; header '# mu = p/q, U0 = n').  Checks:
 1. every |x_n| <= mu;
 2. the orbit from (w,u) = (0,0) never meets a tie s = 0 after step 1 where the bit convention would matter
    (ties are reported; the run uses sign(0) = +1 as in the note);
 3. the final state is a turning state: -a < w <= 0 and u >= U0, or 0 <= w < a and u <= -U0   (a = 1 - mu);
 4. phi(U0) = 2 mu U0 - 3 sqrt(2 b (U0+2)) - 1 - mu^2 > 0 (b = 1 + mu), checked without square roots, and U0 >= 8.
With Theorem C of the note (half-swing estimate) this proves the orbit continued by the pump rule is unbounded."""
import sys
from fractions import Fraction as Fr
lines=open(sys.argv[1]).read().split("\n")
hdr=lines[0]; mu=Fr(hdr.split("mu =")[1].split(",")[0].strip()); U0=Fr(hdr.split("U0 =")[1].split(";")[0].strip())
xs=[Fr(l) for l in lines[1:] if l.strip()]
a=1-mu; b=1+mu
w=u=Fr(0); ties=0; peak=Fr(0)
for n,x in enumerate(xs,1):
    assert abs(x)<=mu, ("input too large at step",n)
    s=w+u+x
    if s==0: ties+=1
    q=1 if s>=0 else -1
    w=w+x-q; u=u+w
    peak=max(peak,abs(u))
print("mu =",mu," word length =",len(xs)," ties s=0 met:",ties)
print("final state (w,u) =",w,u," =",float(w),float(u),"  max |u| along the way =",float(peak))
assert (-a<w<=0 and u>=U0) or (0<=w<a and u<=-U0), "final state is not a turning state above U0"
lhs=2*mu*U0-1-mu*mu
assert U0>=8 and lhs>0 and lhs*lhs>9*2*b*(U0+2), "phi(U0) > 0 fails"
print("OK: final state is a turning state with |u| >=",U0,"and phi(U0) > 0.")
