#!/usr/bin/env python3
"""Supports: Example "Merge times, observed" of the note "nilsystems", second part (floating point, illustration only):
region for J=[184/400,200/400] has area 7.40609375; the reset state has two lifts, which merge within 3 steps for 300
random phase pairs; the largest merge time seen over random and boundary starts is 40.

Merge times for a high-area certificate: greedy J=[184/400,200/400] (area 7.406). Input c=0.48+sqrt2/1000 plus
tones 0.004cos(2pi(n*golden+p1)) + 0.003cos(2pi(n/3+p2)). Random and boundary-adversarial starts."""
import sys, math, random
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import merge_adv as M
from cover_area import cover
import numpy as np
ok,gen,R=cover(1,1,184,200,400,8); assert ok
S=8*400; M.cells=set(map(tuple,(np.argwhere(R)-S).tolist()))
ws=[k for (k,_) in M.cells]; us=[l for (_,l) in M.cells]
M.wmin,M.wmax=min(ws)/400,(max(ws)+1)/400; M.umin,M.umax=min(us)/400,(max(us)+1)/400
M.th=[(math.sqrt(5)-1)/2,1/3]; M.amp=[0.004,0.003]; M.c=0.48+math.sqrt(2)/1000
random.seed(2); print("area",len(M.cells)/400**2)
rt=[];nls=[]
for k in range(5000):
    psi=[random.random() for _ in range(2)]; t,nl,ma=M.merge_time(psi,2*random.random(),2*random.random()); rt.append(t); nls.append(nl)
print("random max",max(rt),"mean",sum(rt)/len(rt),"lifts",{k:nls.count(k) for k in set(nls)})
zt=[M.merge_time([random.random(),random.random()],0.0,0.0)[0] for _ in range(300)]
print("zero state max",max(zt),"lifts of 0:",len(M.lifts(0.0,0.0)))
bc=[(i,j) for (i,j) in M.cells if any((i+a,j+b) not in M.cells for a,b in ((1,0),(-1,0),(0,1),(0,-1)))]
best=0
for k in range(3000):
    i,j=random.choice(bc); w=(i+random.choice([0,1]))/400; u=(j+random.random())/400
    if random.random()<.5: w,u=(i+random.random())/400,(j+random.choice([0,1]))/400
    t=M.merge_time([random.random(),random.random()],w%2,u%2)[0]; best=max(best,t)
print("boundary max",best)
