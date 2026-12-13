#!/usr/bin/env python3
"""Supports: Example "Merge times, observed" of the note "nilsystems", first part (floating point, illustration only, not part of
any proof): region for J=[-1/20,1/20] has area 6.1915; the reset state has one lift; over 3000 random starts the largest
merge time is 17 (mean 1.34); boundary starts and a local search give 18.

Greedy gamma=1, P = exact cover for J=[-1/20,1/20], N=400 (built with cover() from cover_area.py). Headline input. For a start xi=(phase vector, (w,u) mod 2) enumerate all
lifts in P, run them with a common float base orbit + exact integer offsets (difference of two lifts is always in Z^2
for gamma=1), report the time when all offsets coincide (= c_n hits 1). Flags near-ties |s|<1e-9."""
import sys, math, random
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from cover_area import cover
N=400; B=6
ok,gen,R=cover(1,1,-20,20,N,B); assert ok
S=B*N
cells=set(map(tuple,(np.argwhere(R)-S).tolist()))
def inP(w,u):
    i=math.floor(w*N); j=math.floor(u*N)
    for di in (0,-1):
        for dj in (0,-1):
            if (i+di,j+dj) in cells:
                # closed cell [i+di,i+di+1]/N x ...
                if (i+di)/N<=w<=(i+di+1)/N and (j+dj)/N<=u<=(j+dj+1)/N: return True
    return False
ws=[k for (k,_) in cells]; us=[l for (_,l) in cells]
wmin,wmax=min(ws)/N,(max(ws)+1)/N; umin,umax=min(us)/N,(max(us)+1)/N
th=[(math.sqrt(5)-1)/2, math.sqrt(5)-2, 1/3]; amp=[0.012,0.006,0.005]; c=(math.sqrt(2)-1)/20
def lifts(w,u):
    out=[]
    for a in range(math.floor((wmin-w)/2)-1, math.ceil((wmax-w)/2)+2):
        for b in range(math.floor((umin-u)/2)-1, math.ceil((umax-u)/2)+2):
            if inP(w+2*a,u+2*b): out.append((2*a,2*b))
    return out
def merge_time(psi,w,u,nmax=200000):
    L=lifts(w,u)
    if not L: return None,0,0
    w0,u0=w+L[0][0],u+L[0][1]
    offs=[(a-L[0][0],b-L[0][1]) for a,b in L]
    nlifts=len(offs); minabs=1e9
    for n in range(nmax):
        if len(set(offs))==1: return n,nlifts,minabs
        x=c+sum(A*math.cos(2*math.pi*(n*t+p)) for A,t,p in zip(amp,th,psi))
        s0=w0+u0+x
        newoffs=[]
        q0=1 if s0>=0 else -1
        for (dw,du) in offs:
            s=s0+dw+du; minabs=min(minabs,abs(s)); q=1 if s>=0 else -1
            ndw=dw+(q0-q); ndu=du+ndw
            newoffs.append((ndw,ndu))
        offs=newoffs
        w0=w0+x-q0; u0=u0+w0
    return -1,nlifts,minabs
if __name__=="__main__":
    random.seed(1)
    print("P area",len(cells)/N**2,"box",wmin,wmax,umin,umax)
    res=[]
    # zero state, many phases (zero state: (0,0) in P; lifts of xi=(0,0) mod 2)
    zt=[]
    for k in range(300):
        psi=[random.random() for _ in range(3)] if k else [0,0,0]
        t,nl,ma=merge_time(psi,0.0,0.0); zt.append(t)
    print("zero state: max merge",max(zt),"mean",sum(zt)/len(zt),"n lifts of (0,0):",len(lifts(0.0,0.0)))
    # random starts
    rt=[]; nls=[]
    for k in range(3000):
        psi=[random.random() for _ in range(3)]; w=2*random.random(); u=2*random.random()
        t,nl,ma=merge_time(psi,w,u); rt.append(t); nls.append(nl)
    print("random: max merge",max(rt),"mean",sum(rt)/len(rt),"lift counts",{k:nls.count(k) for k in set(nls)})
    # adversarial: points within 1e-7 of cell-boundary of P (boundary cells), then hill-climb on merge time
    bcells=[(i,j) for (i,j) in cells if any((i+a,j+b) not in cells for a,b in ((1,0),(-1,0),(0,1),(0,-1)))]
    best=(0,None)
    for k in range(1500):
        i,j=random.choice(bcells); side=random.randrange(4)
        tpar=random.random(); eps=random.choice([0,1e-12,1e-9,1e-6])
        if side==0: w,u=i/N+eps,(j+tpar)/N
        elif side==1: w,u=(i+1)/N-eps,(j+tpar)/N
        elif side==2: w,u=(i+tpar)/N,j/N+eps
        else: w,u=(i+tpar)/N,(j+1)/N-eps
        psi=[random.random() for _ in range(3)]
        t,nl,ma=merge_time(psi,w%2,u%2)
        if t is not None and t>best[0]: best=(t,(psi,w,u,nl))
    print("boundary starts: max merge",best[0],"at",best[1])
    # hill-climb from best
    t0,(psi,w,u,nl)=best
    cur=(t0,psi,w,u)
    for it in range(2000):
        sc=10**random.uniform(-9,-2)
        psi2=[(p+random.gauss(0,sc))%1 for p in cur[1]]; w2=(cur[2]+random.gauss(0,sc)); u2=(cur[3]+random.gauss(0,sc))
        t,nl,ma=merge_time(psi2,w2%2,u2%2)
        if t is not None and t>=cur[0]: cur=(t,psi2,w2,u2)
    print("hill-climb: max merge",cur[0],"at psi,w,u",cur[1:])
