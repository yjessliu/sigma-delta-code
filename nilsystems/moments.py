"""Supports, in the note "nilsystems": the fourth-moment remark after the chirp lemma (floating point; over about 1800
convergent denominators, classical constants and 300 random beta, and a hill-climb over partial quotients with
q <= 2500, the largest ratio E|Sigma_q|^4/q^2 found was 1.70); the count 2n^2 - n of solutions used for degree D >= 3;
the numerical maximum of J_0 on [25, 5000] (about 0.157).  The search is random: the seed below fixes it.
Needs numpy and scipy."""
import numpy as np, math, random
random.seed(0)
from fractions import Fraction
from scipy.special import j0
def M4(beta,n):
    m=np.arange(n); ph=np.exp(2j*np.pi*beta*(m*(m-1)/2))
    # A_s = sum_{m1+m2=s} ph[m1]ph[m2] = convolution
    A=np.convolve(ph,ph); return float(np.sum(np.abs(A)**2))
def M2(beta,n): return n
def cf_dens(beta,K=40,qmax=3000):
    a=[];x=beta;qs=[];q0,q1=1,0
    for _ in range(K):
        ai=math.floor(x); q0,q1=q1,ai*q1+q0
        if q1>qmax: break
        qs.append(q1); f=x-ai
        if f<1e-12: break
        x=1/f
    return qs
worst=(0,None)
cnt=0
betas=[(math.sqrt(5)-1)/2, math.sqrt(2)-1, math.e-2, math.pi-3, (math.sqrt(3)-1)]+[random.random() for _ in range(300)]
for b in betas:
    for q in cf_dens(b):
        if q<3: continue
        r=M4(b,q)/q**2; cnt+=1
        if r>worst[0]: worst=(r,(b,q))
print("random+classical: instances",cnt,"worst E|T_q|^4/q^2",worst)
# adversarial: beta = [0;a1,a2,...] with chosen partial quotients, hill-climb on partial quotients
def frombcf(a):
    x=0.0
    for ai in reversed(a): x=1/(ai+x)
    return x
best=(0,None)
for trial in range(400):
    a=[random.choice([1,1,1,2,3,5,10,50]) for _ in range(12)]
    for it in range(30):
        b=frombcf(a); qs=cf_dens(b,qmax=2500)
        val=max([M4(b,q)/q**2 for q in qs if q>=3] or [0]); cnt+=1
        a2=a[:]; i=random.randrange(len(a2)); a2[i]=max(1,a2[i]+random.choice([-2,-1,1,2,10]))
        b2=frombcf(a2); qs2=cf_dens(b2,qmax=2500)
        v2=max([M4(b2,q)/q**2 for q in qs2 if q>=3] or [0])
        if v2>=val: a=a2; val=v2
    if val>best[0]: best=(val,a)
print("hill-climb on partial quotients: total evals",cnt,"worst ratio",best)
# non-CF n: how bad can E|T_n|^4/n^2 get (expected large near rationals)
print("non-CF n example (golden, n=1..400) max ratio", max(M4((math.sqrt(5)-1)/2,n)/n**2 for n in range(3,400)))
# d>=3 exact count 2n^2-n: brute count of solutions m1+m2=m3+m4, m1^2+m2^2=m3^2+m4^2
for n in [5,17,40]:
    c=0
    for m1 in range(n):
        for m2 in range(n):
            for m3 in range(n):
                m4=m1+m2-m3
                if 0<=m4<n and m1*m1+m2*m2==m3*m3+m4*m4: c+=1
    print("d>=3 count n=",n,c,2*n*n-n)
x=np.linspace(25,5000,2000000); print("max J0 on [25,5000]",j0(x).max())
