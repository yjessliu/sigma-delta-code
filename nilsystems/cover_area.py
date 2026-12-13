#!/usr/bin/env python3
"""Supports: Definition "Certified region" and the table of certified intervals in the note "nilsystems" (areas 7.7311,
6.1915, 7.9001, 7.2628).  Library module used by chord_cert.py, merge_adv.py and merge_hiarea.py; also runnable alone.

EXACT (integer arithmetic) certificate: a union R of closed grid cells (side h = 1/N) in the (w,u) plane with
   M_x(R) subset R  for EVERY input value x in [m0/N, m1/N] and either bit on the switching line,
for the second-order one-bit scheme  s = w + gamma*u + x, q = sign(s), w' = w + x - q, u' = u + w',
gamma = gnum/gden (gamma = 1 greedy, 1/2 Daubechies-DeVore).  Reports area(R) = #cells / N^2.
If area(R) < 8 then (the tiling lemma of the note) the invariant set over the rotation base is a single tile.

Soundness. Take (w,u) in cell (i,j) = [i,i+1]x[j,j+1] (units h) and x in [m0,m1] (units h).
  Bit +1 possible only if max s >= 0:  gden*(i+1) + gnum*(j+1) + gden*m1 >= 0   (gamma>0, all in units h, times gden)
  Bit -1 possible only if min s <= 0:  gden*i + gnum*j + gden*m0 <= 0.
  w' = w + x - q*N  lies in [i+m0-qN, i+1+m1-qN], a union of cells k = i+m0-qN .. i+m1-qN.
  For w' in cell k, u' = u + w' lies in [j+k, j+k+2]: cells j+k, j+k+1.
All such cells are marked (a superset of the image). Iteration from seed cells until no new cell: then R is closed.
An independent second pass (closed()) re-checks the closure of the final R.
Usage: cover_area.py gnum gden m0 m1 N B   (B: window half-width in units of 1; abort if exceeded)"""
import sys, numpy as np
def images(i,j,q,g1,g2,m0,m1,N):
    ok=(g2*(i+1)+g1*(j+1)+g2*m1>=0) if q==1 else (g2*i+g1*j+g2*m0<=0)
    ii=i[ok]; jj=j[ok]; out=[]
    for d in range(m0,m1+1):
        k=ii+d-q*N
        for e in (0,1):
            out.append((k,jj+k+e))
    return out
def cover(g1,g2,m0,m1,N,B,maxcells=None):
    S=B*N; R=np.zeros((2*S+2,2*S+2),dtype=bool)
    front=np.array([(0,0),(-1,0),(0,-1),(-1,-1)],dtype=np.int64)
    R[front[:,0]+S,front[:,1]+S]=True; gen=0
    while len(front):
        i=front[:,0]; j=front[:,1]; newm=[]
        for q in (1,-1):
            for k,jp in images(i,j,q,g1,g2,m0,m1,N):
                if len(k)==0: continue
                if (np.abs(k)>=S).any() or (np.abs(jp)>=S).any(): return None,gen,R
                fresh=~R[k+S,jp+S]
                if fresh.any():
                    a=k[fresh]; b=jp[fresh]; R[a+S,b+S]=True; newm.append(np.stack([a,b],1))
        front=np.unique(np.concatenate(newm),axis=0) if newm else np.zeros((0,2),dtype=np.int64)
        gen+=1
        if maxcells and R.sum()>maxcells: return None,gen,R
    return True,gen,R
def closed(R,g1,g2,m0,m1,N,S):
    idx=np.argwhere(R)-S; i=idx[:,0]; j=idx[:,1]
    for q in (1,-1):
        for k,jp in images(i,j,q,g1,g2,m0,m1,N):
            if not R[k+S,jp+S].all(): return False
    return True
if __name__=="__main__":
    g1,g2,m0,m1,N,B=map(int,sys.argv[1:7])
    ok,gen,R=cover(g1,g2,m0,m1,N,B,maxcells=int(9*N*N))
    S=B*N
    if ok is None:
        print(f"gamma={g1}/{g2} x in [{m0}/{N},{m1}/{N}]: ABORT at gen {gen} (left window or area>9), cells={int(R.sum())} area>={R.sum()/N**2:.3f}")
    else:
        assert closed(R,g1,g2,m0,m1,N,S), "closure check failed"
        n=int(R.sum())
        from fractions import Fraction
        A=Fraction(n,N*N)
        print(f"gamma={g1}/{g2} x in [{m0}/{N},{m1}/{N}]: CLOSED gen {gen}, cells={n}, area={A} = {float(A):.4f}  {'< 8: SINGLE TILE CERTIFIED' if A<8 else '>= 8'}")
