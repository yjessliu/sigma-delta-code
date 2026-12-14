# Parametric exact box iteration over a fibre-parameter interval I (x=4/5, gamma=1/2 default).
# Endpoints are affine in r: (a,s) = a + s*r, exact Fractions. Every comparison must have constant sign on I;
# otherwise the interval is split at the exact crossing (point {rc} handled separately). On an interval where
# Mbar^k(B_r) = Mbar^{k+1}(B_r) holds as affine data, K_r = that set for EVERY r in I (B contains K; fixed set is in K).
import sys, functools
from fractions import Fraction as F
from math import gcd
x=F(4,5); g=F(1,2)
a1=x+1; DEL=F(gcd(a1.numerator,2*a1.denominator),a1.denominator); JP=int((x-1)/DEL); JM=int((x+1)/DEL)
class Split(Exception):
    def __init__(s,rc): s.rc=rc
class Iv:
    def __init__(s,lo,loc,hi,hic): s.lo,s.loc,s.hi,s.hic=lo,loc,hi,hic
    def point(s): return s.lo==s.hi
    def __repr__(s): return ("[" if s.loc else "(")+str(s.lo)+","+str(s.hi)+("]" if s.hic else ")")
def sign(f,I):
    a,sl=f
    if sl==0: return (a>0)-(a<0)
    rc=-a/sl
    if I.point():
        v=a+sl*I.lo; return (v>0)-(v<0)
    if I.lo<rc<I.hi: raise Split(rc)
    if rc==I.lo and I.loc: raise Split(rc)
    if rc==I.hi and I.hic: raise Split(rc)
    mid=(I.lo+I.hi)/2; v=a+sl*mid; return (v>0)-(v<0)
def sub(p,q): return (p[0]-q[0],p[1]-q[1])
def add(p,q): return (p[0]+q[0],p[1]+q[1])
def cmpv(p,q,I): return sign(sub(p,q),I)
def step(X,I):
    Y={}
    for j,L in X.items():
        tau=(-(j*DEL+x)/g, -1/g)          # u >= tau iff plus
        for lo,hi in L:
            if cmpv(hi,tau,I)>=0:
                j2=j+JP; sh=(j2*DEL,F(1)); l2=lo if cmpv(lo,tau,I)>=0 else tau
                Y.setdefault(j2,[]).append((add(l2,sh),add(hi,sh)))
            if cmpv(lo,tau,I)<=0:
                j2=j+JM; sh=(j2*DEL,F(1)); h2=hi if cmpv(hi,tau,I)<=0 else tau
                Y.setdefault(j2,[]).append((add(lo,sh),add(h2,sh)))
    out={}
    for j,L in Y.items():
        L=sorted(L,key=functools.cmp_to_key(lambda P,Q: cmpv(P[0],Q[0],I) or cmpv(P[1],Q[1],I)))
        M=[]
        for lo,hi in L:
            if M and cmpv(lo,M[-1][1],I)<=0:
                if cmpv(hi,M[-1][1],I)>0: M[-1]=(M[-1][0],hi)
            else: M.append((lo,hi))
        out[j]=M
    return out
def box(I):
    js=[j for j in range(-200,200) if (I.lo+j*DEL)<=F(76,10) and (I.hi+j*DEL)>=F(-76,10)]
    return {j:[((F(-140),F(0)),(F(60),F(0)))] for j in js}
def canon(X): return {j:tuple(L) for j,L in X.items() if L}
def solve(I0,kmax=5000,maxjobs=100000,log=None):
    jobs=[(I0,box(I0),0)]; done=[]; fail=[]
    while jobs:
        I,X,k=jobs.pop()
        while True:
            if k>=kmax: fail.append((I,k)); break
            try: Y=step(X,I)
            except Split as e:
                rc=e.rc
                parts=[]
                if I.lo<rc: parts.append(Iv(I.lo,I.loc,rc,False))
                parts.append(Iv(rc,True,rc,True))
                if rc<I.hi: parts.append(Iv(rc,False,I.hi,I.hic))
                for P in parts:
                    if P.point() or P.lo<P.hi: jobs.append((P,X,k))
                break
            if canon(Y)==canon(X): done.append((I,canon(X),k)); break
            X=Y; k+=1
        if len(done)+len(fail)+len(jobs)>maxjobs: break
    return done,fail,jobs
if __name__=="__main__":
    lo=F(sys.argv[1]); hi=F(sys.argv[2]); kmax=int(sys.argv[3]) if len(sys.argv)>3 else 5000
    import time; t0=time.time()
    done,fail,jobs=solve(Iv(lo,True,hi,True),kmax)
    print("intervals solved",len(done),"failed",len(fail),"pending",len(jobs),"time",round(time.time()-t0,1))
    nseg=0
    for I,X,k in sorted(done,key=lambda z:z[0].lo):
        n=sum(len(L) for L in X.values()); nseg=max(nseg,n)
        print(I,"steps",k,"pieces",n, "length@mid", float(sum((h[0]+h[1]*(I.lo+I.hi)/2)-(l[0]+l[1]*(I.lo+I.hi)/2) for L in X.values() for l,h in L)))
    for I,k in fail: print("FAIL",I,k)
