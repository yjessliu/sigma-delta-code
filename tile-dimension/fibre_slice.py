# Exact slice K ∩ F_r on an irrational fibre for rational x, rational gamma.
# Intervals with open/closed flags; iterate X <- M(X) from a box; numbers in Q(sqrt D).
import sys
from fractions import Fraction as F
from qsqrt import Q
from math import gcd

def run(x,gam,r,W,U,T,report=(),verbose=True,fixcheck=None):
    x=F(x);gam=F(gam)
    a=x+1; den=a.denominator; g=gcd(a.numerator,2*den); delta=F(g,den); n=int(2/delta)
    # lines k with |w_k|<=W
    ks=[k for k in range(-2000,2000) if abs(float(r+k*delta))<=W]
    X={k:[(Q(-U),True,Q(U),True)] for k in ks}
    def norm(L):
        L=[I for I in L if I[0]<I[2] or (I[0]==I[2] and I[1] and I[3])]
        L.sort(key=lambda I:(float(I[0])))
        # exact sort
        import functools
        def cmp(I,J):
            if I[0]<J[0]: return -1
            if J[0]<I[0]: return 1
            return (0 if I[1]==J[1] else (-1 if I[1] else 1))
        L.sort(key=functools.cmp_to_key(cmp))
        out=[]
        for I in L:
            if out:
                P=out[-1]
                if I[0]<P[2] or (I[0]==P[2] and (P[3] or I[1])):
                    # merge
                    if P[2]<I[2]: out[-1]=(P[0],P[1],I[2],I[3])
                    elif P[2]==I[2]: out[-1]=(P[0],P[1],P[2],P[3] or I[3])
                    continue
            out.append(I)
        return out
    hist=[]
    for t in range(1,T+1):
        Y={}
        for k,L in X.items():
            w=r+k*delta
            tk=(w+x)*(F(-1)/gam)   # l>=0 iff u>=tk
            for (lo,lc,hi,hc) in L:
                # plus part: u>=tk
                if hi>tk or (hi==tk and hc):
                    if lo>tk or (lo==tk and lc): plo,plc=lo,lc
                    elif lo<tk: plo,plc=tk,True
                    else: plo,plc=tk,True
                    wp=w+x-1; kp=k+int((x-1)/delta)
                    Y.setdefault(kp,[]).append((plo+wp,plc,hi+wp,hc))
                # minus part: u<tk
                if lo<tk:
                    if hi<tk: mhi,mhc=hi,hc
                    else: mhi,mhc=tk,False
                    wm=w+x+1; km=k+int((x+1)/delta)
                    Y.setdefault(km,[]).append((lo+wm,lc,mhi+wm,mhc))
        X={k:norm(L) for k,L in Y.items()}
        X={k:L for k,L in X.items() if L}
        key=tuple(sorted((k,tuple((I[0].a,I[0].b,I[1],I[2].a,I[2].b,I[3]) for I in L)) for k,L in X.items()))
        if fixcheck is not None:
            if key==fixcheck.get('prev'):
                fixcheck['fixed_at']=t
                if verbose: print(f"EXACT FIXED POINT X=M(X) at t={t}",flush=True)
                break
            fixcheck['prev']=key
        if t in report or t==T:
            tot=sum((float(I[2])-float(I[0])) for L in X.values() for I in L)
            nI=sum(len(L) for L in X.values())
            hist.append((t,tot,nI))
            if verbose: print(f"t={t} total length={tot:.12f} (/(2n)={tot/(2*n):.9f}) intervals={nI} lines={len(X)}",flush=True)
    return X,n,delta

if __name__=="__main__":
    pass
