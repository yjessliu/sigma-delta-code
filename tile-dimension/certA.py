# Certify: for EVERY r in [lo,hi], M̄^k(B_r) ⊂ N_eps(X) line by line (X = exact fixed set at r=1/10), hence K_r ⊂ N_eps(X).
# Parametric exact (param2.run for exactly k steps); piece endpoints affine in r, so checks at interval ends suffice.
import sys
from fractions import Fraction as F
from param2 import run
from outer import run as orun
lo=F(sys.argv[1]); hi=F(sys.argv[2]); K=int(sys.argv[3]); eps=F(sys.argv[4]) if len(sys.argv)>4 else F(9,100)
_,X0,fx=orun(F(1,10),F(-15,2),F(51,10),F(-140),F(60),5000); assert fx
jobs,kk=run(lo,hi,K)
bad=0; worst=F(0)
for I,X,dn in jobs:
    for j,L in X.items():
        XJ=X0.get(j,[])
        for l,h in L:
            ok=False
            for xa,xb in XJ:
                if all(l[0]+l[1]*r>=xa-eps and h[0]+h[1]*r<=xb+eps for r in (I.lo,I.hi)):
                    ok=True
                    worst=max(worst,max(max(xa-(l[0]+l[1]*r),(h[0]+h[1]*r)-xb) for r in (I.lo,I.hi)))
                    break
            if not ok: bad+=1; print("FAIL piece",I,j,l,h) if bad<10 else None
print("RESULT k=",K,"intervals",len(jobs),"failures",bad,"worst deviation",float(worst),"eps",eps,flush=True)
