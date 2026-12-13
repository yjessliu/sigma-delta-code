#!/usr/bin/env python3
"""Supports, in the note "nilsystems":
  (1) the table of certified regions (Definition "Certified region"): for each interval J the script builds the cell
      set R of cover_area.py and checks, in integer arithmetic, (i) R is a finite union of closed squares (side 1/N),
      (ii) closure M_x(R) in R for all x in J, either bit on s = 0 (a second, separate pass), (iii) R + (2Z)^2 = R^2
      and area(R) < 8, (iv) (0,0) is interior (the four cells at the origin are in R).  -> line "REGION ... CERTIFIED".
  (2) the "Rational constants" paragraph of the section "What is not covered": the chord condition (C) below, which
      holds on the stated ranges and FAILS for the greedy rule at J = [192/400, 208/400] (c = 1/2) and for the
      Daubechies-DeVore interval [-40/400, 40/400].  -> line "chord condition: holds / FAILS".
  A failed chord condition does not affect the region certificate (1).
Checks (all integer arithmetic):
 (T) R + 2Z^2 = R^2  (every torus cell is covered), so every lattice class meets R.
 (C) for every r >= 1 such that some c = 2p/r - 1 lies in J:  for a.e. t,  sum_k chord_R(t + 2k/r) < 4r,
     where chord_R(t) = length of {u : (t,u) in R}  (= h * #cells in the column of t, for t off the grid).
     r <= r0 is checked exactly (piecewise-constant evaluation on a grid of step 1/(N r));
     r > r0 by the bound sum_k chord(t+2k/r) <= (r/2) area(R) + V, V = total variation of chord_R,
     with r0 = floor(V / (4 - area/2)) (requires area < 8).
Usage: chord_cert.py g1 g2 m0 m1 N B"""
import sys, numpy as np
from fractions import Fraction as Fr
from math import gcd, floor
from cover_area import cover, closed
g1,g2,m0,m1,N,B=map(int,sys.argv[1:7])
ok,gen,R=cover(g1,g2,m0,m1,N,B); assert ok; S=B*N
assert closed(R,g1,g2,m0,m1,N,S)
ncell=int(R.sum()); area=Fr(ncell,N*N); assert area<8
# (T) torus cover: cells mod 2N in each coordinate
idx=np.argwhere(R)-S
T=np.zeros((2*N,2*N),dtype=bool); T[idx[:,0]%(2*N), idx[:,1]%(2*N)]=True
torus_ok=bool(T.all())
# column counts: col[i] = number of cells with first index i  (i from -S..S)
col=R.sum(axis=1).astype(np.int64)        # index i+S
V=int(np.abs(np.diff(np.concatenate([[0],col,[0]]))).sum())   # variation in units of h (=1/N)
Vf=Fr(V,N)
r0=floor(Vf/(4-area/2))
def rs_in_J():
    out=[]
    for r in range(1,r0+1):
        # exists p with m0/N <= 2p/r - 1 <= m1/N  <=>  r(N+m0) <= 2pN <= r(N+m1)
        lo=-(-r*(N+m0)//(2*N)); hi=(r*(N+m1))//(2*N)
        if lo<=hi: out.append(r)
    return out
worst=[]
allok=torus_ok
for r in rs_in_J():
    # t = (s + 1/2)/(N r), s = 0..2N-1 (one period 2/r); column of t + 2k/r is floor((2s+1+4kN)/(2r))
    s=np.arange(2*N,dtype=np.int64)
    tot=np.zeros(2*N,dtype=np.int64)
    kmin=(-S*2*r - 1)//(4*N) - 1; kmax=(S*2*r)//(4*N)+1
    for k in range(kmin,kmax+1):
        ci=(2*s+1+4*k*N)//(2*r)
        inside=(ci>=-S)&(ci<S)
        tot[inside]+=col[ci[inside]+S]
    mx=Fr(int(tot.max()),N)
    good= mx < 4*r
    allok = allok and good
    worst.append((float(mx/(4*r)),r,str(mx)))
worst.sort(reverse=True)
origin_ok=all(R[a+S,b+S] for a in (-1,0) for b in (-1,0))
region_ok=torus_ok and origin_ok and area<8
print(f"gamma={g1}/{g2} J=[{m0}/{N},{m1}/{N}] cells={ncell} area={area} = {float(area):.4f}; closed=True torus_cover={torus_ok} "
      f"origin_interior={origin_ok} => REGION {'CERTIFIED' if region_ok else 'NOT CERTIFIED'}; "
      f"chord condition (V={float(Vf):.3f}, r0={r0}, r checked={len(worst)}, worst max_sum/(4r)={worst[0] if worst else None}): "
      f"{'holds' if (allok and torus_ok) else 'FAILS'}")
