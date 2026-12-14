# Integer version of param.py (x=4/5, g=1/2 only). Endpoint (A,s) means A/5 + s*r with A,s ints (all data lie in
# (1/5)Z + Z r: box ends are integers, shifts are j/5 + r, thresholds are -2(j/5+4/5) - 2r).
# Same splitting semantics as param.py. Iv endpoints are Fractions.
import functools
from fractions import Fraction as F
from param import Iv, Split
JP=-1; JM=9
def val_sign(A,s,r):   # sign of A/5 + s r at Fraction r
    v=A*r.denominator+5*s*r.numerator; return (v>0)-(v<0)
def sign(A,s,I):
    if s==0: return (A>0)-(A<0)
    if I.lo==I.hi: return val_sign(A,s,I.lo)
    rc=F(-A,5*s)
    if I.lo<rc<I.hi: raise Split(rc)
    if rc==I.lo and I.loc: raise Split(rc)
    if rc==I.hi and I.hic: raise Split(rc)
    return val_sign(A,s,(I.lo+I.hi)/2)
def cmpv(p,q,I): return sign(p[0]-q[0],p[1]-q[1],I)
def step(X,I):
    Y={}
    for j,L in X.items():
        tau=(-2*j-8,-2)
        for lo,hi in L:
            if cmpv(hi,tau,I)>=0:
                j2=j+JP; l2=lo if cmpv(lo,tau,I)>=0 else tau
                Y.setdefault(j2,[]).append(((l2[0]+j2,l2[1]+1),(hi[0]+j2,hi[1]+1)))
            if cmpv(lo,tau,I)<=0:
                j2=j+JM; h2=hi if cmpv(hi,tau,I)<=0 else tau
                Y.setdefault(j2,[]).append(((lo[0]+j2,lo[1]+1),(h2[0]+j2,h2[1]+1)))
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
    js=[j for j in range(-200,200) if (I.lo+F(j,5))<=F(76,10) and (I.hi+F(j,5))>=F(-76,10)]
    return {j:[((-700,0),(300,0))] for j in js}
def canon(X): return {j:tuple(L) for j,L in X.items() if L}
def to_frac(X): return {j:[((F(l[0],5),F(l[1])),(F(h[0],5),F(h[1]))) for l,h in L] for j,L in X.items()}
