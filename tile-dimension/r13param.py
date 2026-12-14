# Cross-check: compare parametric engine (param2) states with single-fibre exact outer.py at sample r inside the interval,
# at the same step count, including split points and interval endpoints.
import sys
from fractions import Fraction as F
from param2 import run
from outer import run as orun
lo=F(sys.argv[1]); hi=F(sys.argv[2]); K=int(sys.argv[3])
jobs,kk=run(lo,hi,K,verbose=False)
ok=0; bad=0
for idx,(I,X,dn) in enumerate(jobs):
    samples=[I.lo,I.hi,(I.lo+I.hi)/2] if not I.point() else [I.lo]
    if not I.loc: samples.remove(I.lo)
    if not I.hic and I.hi in samples: samples.remove(I.hi)
    if idx%max(1,len(jobs)//12)!=0 and not I.point(): continue
    for r in samples:
        Xr={j:[(l[0]+l[1]*r,h[0]+h[1]*r) for l,h in L] for j,L in X.items() if L}
        k2,Y,fx=orun(r,F(-38,5)-(hi-r),F(38,5)+(r-lo),F(-140),F(60),K)
        Y={j:L for j,L in Y.items() if L}
        if Xr==Y: ok+=1
        else: bad+=1; print("MISMATCH r=",r,I)
print("RESULT samples ok",ok,"mismatch",bad,flush=True)
