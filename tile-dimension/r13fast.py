# Cross-check for the zone-M engine: for a chunk [lo,hi], take certM.run's final sub-intervals and compare the affine data,
# evaluated at sample r (endpoints, split points, midpoints, and an irrational-like r is impossible in Fractions so we
# use dense rationals with large denominators), with the single-fibre engine outer.py run to its own fixed point from
# the same initial box. Also checks: fixed sets computed independently agree.
import sys, random
from fractions import Fraction as F
from certM import run
from outer import run as orun
random.seed(1)
lo=F(sys.argv[1]); hi=F(sys.argv[2])
jobs,k=run(lo,hi,20000)
ok=bad=0
for I,X,dn in jobs:
    assert dn
    S=[]
    if I.loc: S.append(I.lo)
    if I.hic: S.append(I.hi)
    if not I.point():
        S.append((I.lo+I.hi)/2)
        for _ in range(2): S.append(I.lo+(I.hi-I.lo)*F(random.randint(1,99999),100000))
    for r in S:
        Xr={j:[(F(l[0],5)+l[1]*r,F(h[0],5)+h[1]*r) for l,h in L] for j,L in X.items() if L}
        _,Y,fx=orun(r,F(-38,5)-(hi-r),F(38,5)+(r-lo),F(-140),F(60),20000)
        Y={j:L for j,L in Y.items() if L}
        if fx and Xr==Y: ok+=1
        else: bad+=1; print("MISMATCH",r,I,fx)
print("RESULT",lo,hi,"subintervals",len(jobs),"samples ok",ok,"mismatch",bad,flush=True)
