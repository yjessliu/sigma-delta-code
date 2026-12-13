#!/usr/bin/env python3
"""Supports: Appendix "The escape word of Theorem D" of the note "varying inputs" (how the word was found; the
proof uses only the word).  python3 escape_path.py 16 100 24 4 25 220 OUT reproduces escape_4_25.txt byte for byte
(stage 1: 291 inputs in (1/100)Z up to |u| >= 24; stage 2: 326 inputs in (1/25)Z up to depth 220.24).  About 2 s.

Search tool (not a proof): builds an explicit input word that drives the zero state to a turning state
with |u| >= U0.  Stage 1: exact BFS on the lattice (1/N1)Z^2 with inputs j/N1, |j| <= m1, until a state with
|u| >= B1 that lies on the coarser lattice (1/N2)Z^2.  Stage 2: BFS on the coarse lattice (inputs j/N2, |j| <= m2)
until a turning state with |u| >= U0.   mu = m1/N1 = m2/N2.  Output: one input per line as a fraction.
The word is checked separately by verify_escape.py."""
import sys, numpy as np
from fractions import Fraction as Fr
def bfs(w0,u0,m,N,Bw,Bu,goal):
    W=Bw*N; U=Bu*N; nw=2*W+1; nu=2*U+1
    par=np.full(nw*nu,-2,dtype=np.int32); inp=np.zeros(nw*nu,dtype=np.int8)
    start=(w0+W)*nu+(u0+U); par[start]=-1
    front=np.array([start],dtype=np.int64); g=None
    while len(front) and g is None:
        w=front//nu-W; u=front%nu-U
        cand=[]
        for x in range(-m,m+1):
            s=w+u+x; q=np.where(s>=0,N,-N)
            w2=w+x-q; u2=u+w2
            ok=(np.abs(w2)<=W)&(np.abs(u2)<=U)
            idx=((w2+W)*nu+(u2+U))[ok]; src=front[ok]
            fresh=par[idx]==-2
            ii,first=np.unique(idx[fresh],return_index=True)
            par[ii]=src[fresh][first]; inp[ii]=x
            cand.append(ii)
            hit=ii[goal(ii//nu-W,ii%nu-U)]
            if len(hit): g=int(hit[0]); break
        front=np.unique(np.concatenate(cand))
    if g is None: return None
    word=[]; c=g
    while par[c]!=-1: word.append(int(inp[c])); c=int(par[c])
    word.reverse()
    return word,(g//nu-W,g%nu-U)
m1,N1,B1,m2,N2,U0,out=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),sys.argv[7]
r=N1//N2; assert N1==r*N2 and m1*N2==m2*N1
res=bfs(0,0,m1,N1,int(4*(B1**0.5+2)),B1+4,lambda w,u:(np.abs(u)>=B1*N1)&(w%r==0)&(u%r==0))
assert res, "stage 1 failed"
word1,(w,u)=res; print("stage 1: length",len(word1),"state",w/N1,u/N1,flush=True)
a2=N2-m2
goal2=lambda w,u: ((w>-a2)&(w<=0)&(u>=U0*N2))|((w<a2)&(w>=0)&(u<=-U0*N2))
res=bfs(w//r,u//r,m2,N2,int(4*(U0**0.5+2)),U0+40,goal2)
assert res, "stage 2 failed"
word2,(w,u)=res; print("stage 2: length",len(word2),"state",w/N2,u/N2)
with open(out,"w") as f:
    f.write(f"# mu = {Fr(m1,N1)}, U0 = {U0}; inputs x_1, x_2, ... one per line\n")
    for j in word1: f.write(str(Fr(j,N1))+"\n")
    for j in word2: f.write(str(Fr(j,N2))+"\n")
