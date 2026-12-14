# Lock-step parametric exact iteration with merging of adjacent r-intervals whose states coincide (affine data).
# States are M̄^k(B_r) as affine-in-r data, exact for every r in the interval (see param.py). An interval is
# DONE when its state is a fixed point; FINAL: every r in [lo,hi] is covered by a DONE interval/point.
import sys, time
from fractions import Fraction as F
from param import step, box, canon, Split, Iv
def adj(I,J):  # I immediately left of J
    return I.hi==J.lo and (I.hic!=J.loc)
def union(I,J): return Iv(I.lo,I.loc,J.hi,J.hic)
def run(lo,hi,kmax=6000,verbose=True,startX=None,k0=0):
    I0=Iv(lo,True,hi,True)
    jobs=[[I0,startX if startX is not None else box(I0),False]]   # interval, state, done
    t0=time.time()
    for k in range(k0,kmax):
        new=[]
        stack=list(reversed(jobs))
        while stack:
            I,X,dn=stack.pop()
            if dn: new.append([I,X,True]); continue
            try:
                Y=step(X,I)
            except Split as e:
                rc=e.rc; parts=[]
                if I.lo<rc: parts.append(Iv(I.lo,I.loc,rc,False))
                parts.append(Iv(rc,True,rc,True))
                if rc<I.hi: parts.append(Iv(rc,False,I.hi,I.hic))
                for P in reversed(parts): stack.append([P,X,False])
                continue
            cy=canon(Y)
            new.append([I,cy,cy==canon(X)])
        # merge
        merged=[]
        for J in new:
            if merged and adj(merged[-1][0],J[0]) and merged[-1][1]==J[1] and merged[-1][2]==J[2]:
                merged[-1][0]=union(merged[-1][0],J[0])
            else: merged.append(J)
        jobs=merged
        nd=sum(1 for J in jobs if J[2])
        if verbose and (k%100==0 or nd==len(jobs)):
            und=[J[0] for J in jobs if not J[2]]
            span=(float(und[0].lo),float(und[-1].hi)) if und else None
            print(f"k={k} jobs={len(jobs)} done={nd} maxpieces={max(sum(len(L) for L in J[1].values()) for J in jobs)} undone_span={span} t={time.time()-t0:.0f}s",flush=True)
        if nd==len(jobs): return jobs,k
    return jobs,None
if __name__=="__main__":
    lo=F(sys.argv[1]); hi=F(sys.argv[2])
    jobs,k=run(lo,hi,int(sys.argv[3]) if len(sys.argv)>3 else 6000)
    print("ALL FIXED at k=",k, "intervals:",len(jobs))
    for I,X,dn in jobs: print(I, "pieces",sum(len(L) for L in X.values()), "done",dn)
