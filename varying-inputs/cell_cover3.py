#!/usr/bin/env python3
"""Supports: Theorem E of the note "varying inputs" (three rows (mu, delta) = (0.3, 0.05), (0.5, 0.04), (0.8, 0.02)).

Rigorous outer approximation, slowly varying inputs: |x_n| <= mu = m h and |x_n - x_{n-1}| <= delta = d h  (h = 1/N).
State (w, u, x_prev); cell (i,j,l) = [i,i+1] x [j,j+1] x [l,l+1] in units of h, with -m <= l <= m-1.  Integer arithmetic only.

Soundness (three-variable version of the grid-cell lemma of the note): take (w,u,x_prev) in cell (i,j,l) and an allowed next input x.
  x lies in [l-d, l+1+d] and in [-m, m], so x lies in a cell [l',l'+1] with max(l-d,-m) <= l' <= min(l+d, m-1).
  Bit +1 is possible only if i+j+l'+3 >= 0.  Then w' = w+x-N lies in cell k = i+l'-N or k = i+l'-N+1,
     u' = u+w' lies in cell j' = j+k or j+k+1, and u' = s-N >= -N gives j'+1 >= -N.
  Bit -1 is possible only if i+j+l' <= 0.  Then k = i+l'+N or i+l'+N+1, j' in {j+k, j+k+1}, and u' <= N gives j' <= N.
  The new state (w', u', x) lies in cell (k, j', l').  The script marks all such cells.
Start: (w,u) = (0,0) and any x_prev (so the first input is unrestricted): the four cells round the origin, every l.
If the script stops, the marked set is invariant, bounded and contains the start: every orbit from zero stays in it.
Usage: cell_cover3.py m d N B"""
import sys, numpy as np
def targets(i,j,l,m,d,N):
    for dl in range(-d,d+1):
        lp=l+dl; okx=(lp>=-m)&(lp<=m-1)
        for q in (1,-1):
            ok=okx&((i+j+lp+3>=0) if q==1 else (i+j+lp<=0))
            if not ok.any(): continue
            ii=i[ok]; jj=j[ok]; ll=lp[ok]
            for e1 in (0,1):
                k=ii+ll-q*N+e1
                for e2 in (0,1):
                    jp=jj+k+e2
                    keep=(jp+1>=-N) if q==1 else (jp<=N)
                    yield k[keep],jp[keep],ll[keep]
def cover(m,d,N,B):
    S=B*N
    R=np.zeros((2*S+2,2*S+2,2*m),dtype=bool)
    f=np.array([(i,j,l) for i in (-1,0) for j in (-1,0) for l in range(-m,m)],dtype=np.int64)
    R[f[:,0]+S,f[:,1]+S,f[:,2]+m]=True
    gen=0
    while len(f):
        new=[]
        for k,jp,ll in targets(f[:,0],f[:,1],f[:,2],m,d,N):
            if len(k)==0: continue
            if (np.abs(k)>=S).any() or (np.abs(jp)>=S).any(): return None,gen
            fresh=~R[k+S,jp+S,ll+m]
            if fresh.any():
                a=np.unique(np.stack([k[fresh],jp[fresh],ll[fresh]],1),axis=0)
                R[a[:,0]+S,a[:,1]+S,a[:,2]+m]=True; new.append(a)
        f=np.unique(np.concatenate(new),axis=0) if new else np.zeros((0,3),dtype=np.int64)
        gen+=1
    idx=np.argwhere(R)-np.array([S,S,m])
    # independent closure pass
    for k,jp,ll in targets(idx[:,0],idx[:,1],idx[:,2],m,d,N):
        assert R[k+S,jp+S,ll+m].all(), "closure check failed"
    return (len(idx),(float(idx[:,0].min()/N),float((idx[:,0].max()+1)/N)),(float(idx[:,1].min()/N),float((idx[:,1].max()+1)/N))),gen
if __name__=="__main__":
    m,d,N,B=map(int,sys.argv[1:5])
    res,gen=cover(m,d,N,B)
    if res is None: print(f"mu={m}/{N}, delta={d}/{N}: ABORT, cover left the window |w|,|u|<{B} at generation {gen} (no conclusion)",flush=True)
    else: print(f"mu={m}/{N}, delta={d}/{N}: CLOSED after {gen} generations. cells={res[0]}, w-range={res[1]}, u-range={res[2]}. PROVED bounded from zero for these (mu, delta).",flush=True)
