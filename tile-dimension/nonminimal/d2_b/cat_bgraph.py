# own boundary graph for Theorem C fibres, built from the Z^2 lattice tiling (nodes (b,c,n), n in Z^2\{0})
import sys,time; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from q5 import *
import sympy as sp
t0=time.time()
u=lambda v: q(v[0])+q(v[1])*IPHI; s=lambda v: q(v[0])-q(v[1])*PHI
taus=[(1,0),(0,0),(-1,0),(-2,-1)]
X={1:(-IPHI,Q5(0)),2:(Q5(0),Q5(1))}
D={1:[(1,0),(2,3)], 2:[(1,0),(2,1),(2,2)]}   # (source b', piece index i)
lo={1:Q5(-1),2:Q5(-1,0)-PHI+Q5(0)}; lo[2]=Q5(Fr(-1,2),Fr(-1,2)); hi={1:PHI,2:PHI}
def Linv(n): return (n[1], n[0]-n[1])     # L=[[2,1],[1,1]] -> L^{-1}=[[1,-1],[-1,2]]
def Linv(n): return (n[0]-n[1], -n[0]+2*n[1])
assert Linv((2,1))==(1,0) and Linv((1,1))==(0,1)
def ok(b,c,n):
    if n==(0,0): return False
    un=u(n); sn=s(n)
    uo = (max(X[b][0],X[c][0]+un,key=float), min(X[b][1],X[c][1]+un,key=float))
    if not uo[0]<uo[1]: return False
    return lo[b]-hi[c] <= sn <= hi[b]-lo[c]
R=6
nodes=[(b,c,(i,j)) for b in (1,2) for c in (1,2) for i in range(-R,R+1) for j in range(-R,R+1) if ok(b,c,(i,j))]
# make sure range R big enough: |s(n)|<=3.3 and |u(n)|<=1.7 => bounded i,j
E={}
for (b,c,n) in nodes:
    out=[]
    for (b1,i1) in D[b]:
        for (c1,i2) in D[c]:
            m=(n[0]+taus[i2][0]-taus[i1][0], n[1]+taus[i2][1]-taus[i1][1])
            n1=Linv(m)
            if ok(b1,c1,n1): out.append(((b1,c1,n1),i1))
    E[(b,c,n)]=out
alive=set(nodes)
while True:
    dead={v for v in alive if not any(w in alive for w,_ in E[v])}
    if not dead: break
    alive-=dead
alive=sorted(alive,key=str)
print("nodes total",len(nodes),"alive",len(alive))
for v in alive: print(v,"->",[w for w,_ in E[v] if w in alive])
idx={v:k for k,v in enumerate(alive)}
M=sp.zeros(len(alive))
for v in alive:
    for w,_ in E[v]:
        if w in idx: M[idx[v],idx[w]]+=1
x=sp.symbols('x'); cp=sp.factor(M.charpoly(x).as_expr()); print("charpoly",cp)
ev=[]

# strongly connected components and their radii
import itertools
G={v:[w for w,_ in E[v] if w in idx] for v in alive}
# Tarjan simple
index={};low={};st=[];on=set();comps=[];cnt=[0]
sys.setrecursionlimit(10000)
def sc(v):
    index[v]=low[v]=cnt[0];cnt[0]+=1;st.append(v);on.add(v)
    for w in G[v]:
        if w not in index: sc(w);low[v]=min(low[v],low[w])
        elif w in on: low[v]=min(low[v],index[w])
    if low[v]==index[v]:
        comp=[]
        while True:
            w=st.pop();on.discard(w);comp.append(w)
            if w==v:break
        comps.append(comp)
for v in alive:
    if v not in index: sc(v)
for comp in comps:
    ii=[idx[v] for v in comp]; sub=M.extract(ii,ii)
    if sub.is_zero_matrix: continue
    print("SCC size",len(comp),"charpoly",sp.factor(sub.charpoly(x).as_expr()))
print("time %.1fs"%(time.time()-t0))
