#!/usr/bin/env python3
"""Supports: Example "The headline input, continued" of the note "nilsystems" (floating point, illustration only): with phases 0,
(1/N) sum mu(n) e_n = -1.17e-3 at N = 1e6 and 1.1e-4 at N = 2e6, against the random-sign size 7.8e-4 and 5.5e-4.

Mobius sums of the error e_n and bits q_n, headline input, reset (zero) state, greedy rule. Prints (1/N) sum mu(n) e_n at checkpoints, and a scale
reference sqrt(sum mu^2 e^2)/N (random-sign size)."""
import math, numpy as np
Nmax=2*10**6
mu=np.ones(Nmax+1,dtype=np.int8); isp=np.ones(Nmax+1,bool); isp[:2]=False
for p in range(2,Nmax+1):
    if isp[p]:
        isp[2*p::p]=False; mu[p::p]*=-1; mu[p*p::p*p]=0
mu[0]=0
th=[(math.sqrt(5)-1)/2, math.sqrt(5)-2, 1/3]; amp=[0.012,0.006,0.005]; c=(math.sqrt(2)-1)/20
n=np.arange(Nmax+1); x=c+sum(A*np.cos(2*np.pi*(n*t)) for A,t in zip(amp,th))
w=u=0.0; e=np.empty(Nmax+1); q=np.empty(Nmax+1)
for k in range(Nmax+1):
    xx=x[k]; s=w+u+xx; qq=1.0 if s>=0 else -1.0; w=w+xx-qq; u=u+w; e[k]=xx-qq; q[k]=qq
ce=np.cumsum(mu*e); cq=np.cumsum(mu*q); c2=np.cumsum((mu*e)**2)
for N in (10**4,10**5,10**6,2*10**6):
    print(N, "mean e", e[:N+1].mean().round(6), "muE/N", ce[N]/N, "muQ/N", cq[N]/N, "rand-scale", math.sqrt(c2[N])/N)
lw=1/np.maximum(n,1); print("log avg mu e:", (np.cumsum(mu*e*lw)[Nmax])/math.log(Nmax))
