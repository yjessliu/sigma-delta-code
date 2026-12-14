# Theorem C, own derivation: exact fibre GIFS, level-n covers (measure upper bounds), gap counts
import sys,time; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from q5 import *
t0=time.time()
L=((2,1),(1,1))
u=lambda v: q(v[0])+q(v[1])*IPHI          # u = v1 + v2/phi
s=lambda v: q(v[0])-q(v[1])*PHI           # s = v1 - phi v2
# check eigen-coordinates exactly on basis vectors
for v in [(1,0),(0,1)]:
    Lv=(L[0][0]*v[0]+L[0][1]*v[1], L[1][0]*v[0]+L[1][1]*v[1])
    assert u(Lv)==PHI*PHI*u(v) and s(Lv)==H*s(v)
a=H
taus=[(1,0),(0,0),(-1,0),(-2,-1)]
cuts=[Q5(0),a,2*a]
print("u(tau)",[u(t) for t in taus],"s(tau)",[s(t) for t in taus])
# u-map on pieces P1=[-1/phi,0),P2=[0,a),P3=[a,2a),P4=[2a,1)
X1=(-IPHI,Q5(0)); X2=(Q5(0),Q5(1))
P=[(-IPHI,Q5(0)),(Q5(0),a),(a,2*a),(2*a,Q5(1))]
for i,(lo,hi) in enumerate(P):
    print("piece",i+1,"image",PHI*PHI*lo+u(taus[i]),PHI*PHI*hi+u(taus[i]))
# GIFS: F1 = (hF1+s1) u (hF2+s4); F2 = (hF1+s1) u (hF2+s2) u (hF2+s3)
st=[s(t) for t in taus]
D={1:[(1,st[0]),(2,st[3])], 2:[(1,st[0]),(2,st[1]),(2,st[2])]}
# hull: iterate exact fixed point of interval hull map; solve by iteration then verify
lo={1:Q5(-10),2:Q5(-10)}; hi={1:Q5(10),2:Q5(10)}
# exact hull via linear fixed point: guess combos by float iteration
fl={1:-10.,2:-10.};fh={1:10.,2:10.}
for _ in range(200):
    fl={b:min(float(H)*fl[c]+float(t) for c,t in D[b]) for b in D}
    fh={b:max(float(H)*fh[c]+float(t) for c,t in D[b]) for b in D}
print("float hull",fl,fh)
def solve(sel):  # sel[b]=(c,t) selected map; fixed point x_b = h x_c + t
    x={}
    for b in (1,2):
        c,t=sel[b]
        if c==b: x[b]=t/(1-H)
    for b in (1,2):
        c,t=sel[b]
        if c!=b:
            if c in x: x[b]=H*x[c]+t
    for b in (1,2):
        if b not in x:
            c,t=sel[b]; c2,t2=sel[c]; x[b]=(H*t2+t)/(1-H*H); 
    for b in (1,2):
        if b not in x: c,t=sel[b]; x[b]=H*x[c]+t
    return x
import itertools
def exact_hull(fn,target):
    for s1 in D[1]:
        for s2 in D[2]:
            x=solve({1:s1,2:s2})
            if all(abs(float(x[b])-target[b])<1e-9 for b in (1,2)): return x
lo=exact_hull(min,fl); hi=exact_hull(max,fh)
for b in (1,2):
    assert lo[b]==min((H*lo[c]+t for c,t in D[b]),key=float) and hi[b]==max((H*hi[c]+t for c,t in D[b]),key=float)
    # exact check of min/max
    assert all(H*lo[c]+t>=lo[b] for c,t in D[b]) and all(H*hi[c]+t<=hi[b] for c,t in D[b])
print("exact hull",lo,hi)
def merge(iv):
    iv=sorted(iv,key=lambda x:float(x[0])); out=[]
    for x in iv:
        if out and x[0]<=out[-1][1]:
            if x[1]>out[-1][1]: out[-1]=(out[-1][0],x[1])
        else: out.append(x)
    return out
C={b:[(lo[b],hi[b])] for b in (1,2)}
res=[]
for n in range(1,int(sys.argv[1]) if len(sys.argv)>1 else 13):
    C={b:merge([(H*l+t,H*r+t) for c,t in D[b] for (l,r) in C[c]]) for b in D}
    m={b:sum((r-l for l,r in C[b]),Q5(0)) for b in D}
    area=(m[1]*IPHI+m[2])/R5   # v-area of union X_b x C_b  (|X1|=1/phi,|X2|=1; Jacobian 1/sqrt5)
    g={b:len(C[b])-1 for b in D}
    res.append((n,float(m[1]),float(m[2]),float(area),g[1],g[2]))
    print(n,"mu1<=%.6f mu2<=%.6f area<=%.6f exact %s gaps %d %d"%(float(m[1]),float(m[2]),float(area),area,g[1],g[2]),flush=True)
print("ratios of gap counts F2:",[res[i+1][5]/res[i][5] for i in range(len(res)-1) if res[i][5]])
print("time %.1fs"%(time.time()-t0))
