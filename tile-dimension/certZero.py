# Certificate near r ≡ 0 (x=4/5, g=1/2). For every r in [lo,hi] (e.g. [-1/200,1/200]):
#  Z_r = M̄^K(B_r) computed parametrically (exact, affine in r on finitely many sub-intervals).
#  (i)  every piece of Z_r lies within distance < 1/10 of exactly one piece of X_0 on its line, which is either a
#       'main' piece or a 'satellite' piece (main = X_0 pieces that persist, listed below).
#  (ii) Zm_r (pieces near main) satisfies M̄(Zm_r) = Zm_r exactly (one parametric step, splitting if needed).
#  (iii) prints Zm_r data so the satellite projection gap can be checked.
import sys
from fractions import Fraction as F
from param import step, canon, Split, Iv
from param2 import run
from outer import run as orun
lo=F(sys.argv[1]); hi=F(sys.argv[2]); K=int(sys.argv[3])
_,X0,fx=orun(F(0),F(-15,2),F(51,10),F(-140),F(60),5000); assert fx
MAIN={0:[(1,3)],1:[(1,3)],2:[(F(4,5),F(14,5))],3:[(F(2,5),F(12,5))],4:[(F(-1,5),F(9,5))],5:[(0,1)],-5:[(-1,0)],
      -4:[(-1,1)],-3:[(F(-1,5),F(9,5))],-2:[(F(2,5),F(12,5))],-1:[(F(4,5),F(14,5))]}
MAIN={j:[(F(a),F(b)) for a,b in L] for j,L in MAIN.items()}
for j,L in MAIN.items():
    for p in L: assert p in X0[j]
SAT={j:[p for p in X0[j] if p not in MAIN.get(j,[])] for j in X0}
jobs,kk=run(lo,hi,K,verbose=False)
def val(f,r): return f[0]+f[1]*r
def dist_ok(l,h,I,a,b):  # piece [l,h] within < 1/10 of [a,b] at both ends of I (affine => on all of I)
    return all(val(l,r)>a-F(1,10) and val(h,r)<b+F(1,10) for r in (I.lo,I.hi))
bad=0; inv_fail=0; nsub=0
def check_inv(I,Zm):
    global inv_fail,nsub
    try: Y=step(Zm,I)
    except Split as e:
        rc=e.rc; parts=[]
        if I.lo<rc: parts.append(Iv(I.lo,I.loc,rc,False))
        parts.append(Iv(rc,True,rc,True))
        if rc<I.hi: parts.append(Iv(rc,False,I.hi,I.hic))
        for P in parts:
            if P.point() or P.lo<P.hi: check_inv(P,Zm)
        return
    nsub+=1
    if canon(Y)!=canon(Zm): inv_fail+=1; print("INVARIANCE FAIL on",I)
for I,X,dn in jobs:
    Zm={}; 
    for j,L in X.items():
        for l,h in L:
            m=[p for p in MAIN.get(j,[]) if dist_ok(l,h,I,*p)]
            s=[p for p in SAT.get(j,[]) if dist_ok(l,h,I,*p)]
            if len(m)+len(s)!=1: bad+=1; print("UNCLASSIFIED",I,j,l,h,m,s)
            elif m: Zm.setdefault(j,[]).append((l,h))
    check_inv(I,Zm)
    print(I,"Zm pieces",sum(len(L) for L in Zm.values()),"Zs pieces",sum(len(L) for L in X.values())-sum(len(L) for L in Zm.values()),
          "Zm",{j:[(str(l[0])+("+%s r"%l[1] if l[1] else ""),str(h[0])+("+%s r"%h[1] if h[1] else "")) for l,h in L] for j,L in sorted(Zm.items())})
print("RESULT K=",K,"subintervals",len(jobs),"unclassified",bad,"invariance checks",nsub,"failures",inv_fail,flush=True)
