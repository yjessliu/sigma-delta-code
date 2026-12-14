# Floating-point random test: is the union of Jitsumatsu's six regions (NOLTA 12 (2021) 75-87, eqs. (19)-(27)) mapped into
# itself by his map (18) at given (alpha, theta)? Not a proof; used only for the remarks on his Figure 6 in Section 9.
# Command: python3 jit_mc.py   (a few seconds)
# Expected output: fraction 1.0 at (1.75,-0.25), (1.8,0), (2,0); below 1 at (25/12,1/4), (1.8,0.5367), (2,0.4472), (2.5,0), (3,0).
import random
from math import sqrt
p=(1+sqrt(5))/2; r=sqrt(2+p); s1=1/p/r; s2=p*p/r
def setup(a,th):
    f0=lambda s:(th*r+(a-p)*s)/(1+a*p)
    f1=lambda s,e:p/(1+a*p)*((th+e)*r-p*(a-p)*s)
    f2=lambda s,e:p*p/(1+a*p)*((th+e*(2-a))*r+p*p*(a-p)*s)
    def inside(s,t):
        if -s2<=s<=-s1: return f0(s)<=t<=f1(s,1) or f2(s,-1)<=t<=f0(s)
        if -s1<=s<=s1: return f0(s)<=t<=f1(s,1) or f1(s,-1)<=t<=f0(s)
        if s1<=s<=s2: return f0(s)<=t<=f2(s,1) or f1(s,-1)<=t<=f0(s)
        return False
    def T(s,t):
        b=1 if ((p-a)*s+(1+a*p)*t)/r-th>=0 else -1
        return (-s/p + b/r, p*t - b*p/r)
    return inside,T
for a,th in [(1.75,-0.25),(1.8,0.0),(2.0,0.0),(25/12,0.25),(1.8,0.5367),(2.0,0.4472),(2.5,0.0),(3.0,0.0)]:
    inside,T=setup(a,th); n=0; ok=0; random.seed(1)
    while n<20000:
        s=random.uniform(-s2,s2); t=random.uniform(-3,3)
        if inside(s,t):
            n+=1; ok+=inside(*T(s,t))
    print(a,th,"fraction of images inside:",ok/n)
