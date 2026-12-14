# Zone M certificate with the integer engine, in chunks [a,a+w] run sequentially (one process).
# For each chunk: lock-step parametric iteration from box B to exact fixed points on every sub-interval.
import sys, time
from fractions import Fraction as F
import param_fast as P
from param import Iv
def adj(I,J): return I.hi==J.lo and (I.hic!=J.loc)
def union(I,J): return Iv(I.lo,I.loc,J.hi,J.hic)
def run(lo,hi,kmax):
    I0=Iv(lo,True,hi,True); jobs=[[I0,P.box(I0),False]]
    for k in range(kmax):
        new=[]; stack=list(reversed(jobs))
        while stack:
            I,X,dn=stack.pop()
            if dn: new.append([I,X,True]); continue
            try: Y=P.step(X,I)
            except P.Split as e:
                rc=e.rc; parts=[]
                if I.lo<rc: parts.append(Iv(I.lo,I.loc,rc,False))
                parts.append(Iv(rc,True,rc,True))
                if rc<I.hi: parts.append(Iv(rc,False,I.hi,I.hic))
                for Q in reversed(parts): stack.append([Q,X,False])
                continue
            cy=P.canon(Y); new.append([I,cy,cy==P.canon(X)])
        merged=[]
        for J in new:
            if merged and adj(merged[-1][0],J[0]) and merged[-1][1]==J[1] and merged[-1][2]==J[2]:
                merged[-1][0]=union(merged[-1][0],J[0])
            else: merged.append(J)
        jobs=merged
        if all(J[2] for J in jobs): return jobs,k
    return jobs,None
if __name__=="__main__":
    a=F(sys.argv[1]); b=F(sys.argv[2]); w=F(sys.argv[3]); kmax=int(sys.argv[4])
    c=a; tot=0
    while c<b:
        d=min(c+w,b); t0=time.time()
        jobs,k=run(c,d,kmax)
        tot+=len(jobs)
        print(f"CHUNK [{c},{d}] {'FIXED' if k is not None else 'NOT FIXED'} k={k} subintervals={len(jobs)} "
              f"maxpieces={max(sum(len(L) for L in J[1].values()) for J in jobs)} time={time.time()-t0:.0f}s",flush=True)
        c=d
    print("DONE total subintervals",tot,flush=True)
