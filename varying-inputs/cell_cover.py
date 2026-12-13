#!/usr/bin/env python3
"""Supports: Theorem B of the note "varying inputs" (mu = 61/400: |w_n| <= 3.1725, |u_n| <= 5.435) and the sharper
bounds quoted after it (mu = 2/200, 10/200, 20/200: |u_n| <= 1.695, 1.775, 2.615).

Rigorous outer approximation of the set reachable from 0 by a union of closed grid cells.
All arithmetic is in integers (units h = 1/N), so the result is exact.

Cell (i,j) = [i h,(i+1) h] x [j h,(j+1) h] in the (w,u) plane.  mu = m h.
Soundness (the grid-cell lemma of the note): take (w,u) in cell (i,j) and |x| <= mu, all in units of h.
  Bit +1 is possible only if s = w+u+x >= 0 somewhere, i.e. i+j+2+m >= 0.  Then w' = w+x-N lies in a closed cell
     [k,k+1] with i-m-N <= k <= i+m-N, and u' = u+w' lies in [j+k, j+k+2], i.e. in cell j' = j+k or j' = j+k+1.
     Also u' = s-N >= -N, so the cell [j',j'+1] containing u' has j'+1 >= -N.
  Bit -1 is possible only if i+j-m <= 0.  Then k in [i-m+N, i+m+N], j' in {j+k, j+k+1}, and u' = s+N <= N gives j' <= N.
The script marks ALL cells (k,j') allowed by these rules (a superset of the image), for both bits.
If it stops with no new cells, the marked set R contains 0 and F(R x [-mu,mu]) is inside R
(for either choice of bit when s = 0).  A second, independent full pass (check_closed) re-tests closure of the final set.
Usage: cell_cover.py m N B     (B = window half-width for |w|,|u| in units of 1; aborts if exceeded)
"""
import sys, numpy as np
def cover(m,N,B,verbose=True):
    S=B*N
    R=np.zeros((2*S+2,2*S+2),dtype=bool)
    front=np.array([(0,0),(-1,0),(0,-1),(-1,-1)],dtype=np.int64)   # the four cells containing the origin
    R[front[:,0]+S,front[:,1]+S]=True
    gen=0
    while len(front):
        i=front[:,0]; j=front[:,1]; newm=[]
        for q in (1,-1):
            ok=(i+j+2+m>=0) if q==1 else (i+j-m<=0)
            ii=i[ok]; jj=j[ok]
            if len(ii)==0: continue
            for d in range(-m,m+1):
                k=ii+d-q*N
                for e in (0,1):
                    jp=jj+k+e
                    keep=(jp>=-N-1) if q==1 else (jp<=N)
                    kk=k[keep]; jk=jp[keep]
                    if len(kk)==0: continue
                    if (np.abs(kk)>=S).any() or (np.abs(jk)>=S).any(): return None,gen
                    fresh=~R[kk+S,jk+S]
                    if fresh.any():
                        a=kk[fresh]; b=jk[fresh]
                        R[a+S,b+S]=True
                        newm.append(np.stack([a,b],1))
        front=np.unique(np.concatenate(newm),axis=0) if newm else np.zeros((0,2),dtype=np.int64)
        gen+=1
        if verbose and gen%20==0: print("  gen",gen,"cells",int(R.sum()),"front",len(front),flush=True)
    idx=np.argwhere(R)-S
    assert check_closed(R,idx,m,N,S), "closure check failed"
    return (int(R.sum()), (float(idx[:,0].min()/N),float((idx[:,0].max()+1)/N)), (float(idx[:,1].min()/N),float((idx[:,1].max()+1)/N))),gen
def check_closed(R,idx,m,N,S):
    """independent pass: every cell required by the rules above is marked"""
    i=idx[:,0]; j=idx[:,1]
    assert R[S,S] and R[S-1,S] and R[S,S-1] and R[S-1,S-1]
    for q in (1,-1):
        ok=(i+j+2+m>=0) if q==1 else (i+j-m<=0)
        ii=i[ok]; jj=j[ok]
        for d in range(-m,m+1):
            k=ii+d-q*N
            for e in (0,1):
                jp=jj+k+e
                keep=(jp+1>=-N) if q==1 else (jp<=N)
                if not R[k[keep]+S,jp[keep]+S].all(): return False
    return True
if __name__=="__main__":
    m,N,B=map(int,sys.argv[1:4])
    res,gen=cover(m,N,B)
    if res is None: print(f"mu={m}/{N}: ABORT, cover left the window |w|,|u|<{B} at generation {gen} (no conclusion)")
    else: print(f"mu={m}/{N}: CLOSED after {gen} generations. cells={res[0]}, w-range={res[1]}, u-range={res[2]}.  Invariant bounded set containing 0: PROVED for this mu.")
