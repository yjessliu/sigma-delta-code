# Prop G2 check: exact rectangle bookkeeping in (u,s) for golden one-cut strip maps; random + boundary c in [1/phi,1)
import sys,random; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from q5 import *
from fractions import Fraction as Fr
def rects(c):
    a=PHI*c-1; b=a+1
    return [((a,PHI*a),(-PHI,Q5(0))),((PHI*a,PHI*a+IPHI),(-PHI,Q5(1))),((PHI*a+IPHI,b),(-IPHI,Q5(1)))]
def img(R,c):
    (u0,u1),(s0,s1)=R; out=[]
    for i,(lo,hi) in enumerate([(u0,min(u1,c,key=float)),(max(u0,c,key=float),u1)]):
        if lo<hi:
            ns=sorted([-s0*IPHI-i,-s1*IPHI-i],key=float)
            out.append(((PHI*lo-i,PHI*hi-i),tuple(ns)))
    return out
def inter(A,B):
    (a0,a1),(b0,b1)=A; (c0,c1),(d0,d1)=B
    l1=max(a0,c0,key=float);h1=min(a1,c1,key=float);l2=max(b0,d0,key=float);h2=min(b1,d1,key=float)
    return (h1-l1)*(h2-l2) if (l1<h1 and l2<h2) else Q5(0)
area=lambda R:(R[0][1]-R[0][0])*(R[1][1]-R[1][0])
def check(c):
    K=rects(c); I=[r for R in K for r in img(R,c)]
    aK=sum((area(R) for R in K),Q5(0)); aI=sum((area(r) for r in I),Q5(0))
    assert aK==R5, aK            # (u,s)-area sqrt5 <=> standard area 1
    assert aI==aK
    for r in I: assert sum((inter(r,R) for R in K),Q5(0))==area(r)   # contained (K's rectangles are disjoint)
    for i in range(len(I)):
        for j in range(i+1,len(I)): assert inter(I[i],I[j])==0
    return True
cs=[IPHI, Q5(Fr(7,10)), Q5(Fr(99,100)), Q5(1)-Q5(Fr(1,10**6))]
random.seed(0)
for _ in range(200):
    t=Fr(random.randint(0,10**6),10**6); cs.append(IPHI+(Q5(1)-IPHI)*t*Fr(999999,10**6))
ok=sum(check(c) for c in cs); print("G2 verified exactly for",ok,"values of c (incl. c=1/phi)")
# adversarial: just outside the range
for c in [IPHI-Q5(Fr(1,1000)), Q5(1), Q5(Fr(11,10)), Q5(Fr(1,2))]:
    try: check(c); print("outside range also OK:",float(c))
    except AssertionError: print("fails outside range, c=",float(c))
