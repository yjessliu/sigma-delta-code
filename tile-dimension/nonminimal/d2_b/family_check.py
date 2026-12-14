# Independent check of claim (B): take the planar strip map defined by the claimant's build() (definition only),
# then: own exact GIFS, own hull, own coarse overlap graph on nodes (b,c,n) [no u-cells], own Sturm count vs lambda,
# own exact gap counts of level-k covers (growth should approach rho_boundary).
import sys,time,math; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','d2_a'))
sys.dont_write_bytecode=True
import qd; from qd import QD; from subst_tile import build
import sympy as sp, numpy as np
def run(sub,K=9):
    t0=time.time(); S=build(sub); lam,mu,uf,sf,X,br,M=S['lam'],S['mu'],S['uf'],S['sf'],S['X'],S['br'],S['M']
    # own check of invariance of the u-map / Markov property
    for (lo,hi,tau,b,c) in br:
        assert X[b][0]<=lo and hi<=X[b][1] and lam*lo+uf(tau)==X[c][0] and lam*hi+uf(tau)==X[c][1]
    D={1:[],2:[]}
    for (lo,hi,tau,b,c) in br: D[c].append((b,tau))     # F_c ⊃ mu F_b + s(tau)
    # sign of mu: may be negative -> hull map flips
    lo={1:-50.0,2:-50.0}; hi={1:50.0,2:50.0}; m=float(mu)
    for _ in range(400):
        lo,hi=({a:min(min(m*lo[b],m*hi[b])+float(sf(t)) for b,t in D[a]) for a in D},
               {a:max(max(m*lo[b],m*hi[b])+float(sf(t)) for b,t in D[a]) for a in D})
    # exact containment check with rational outer bounds (sound: any invariant enclosing interval contains F)
    from fractions import Fraction as Fr
    LO={a:QD(Fr(lo[a]).limit_denominator(10**6)-Fr(1,10**5)) for a in D}; HI={a:QD(Fr(hi[a]).limit_denominator(10**6)+Fr(1,10**5)) for a in D}
    for a in D:
        for b,t in D[a]:
            p,q=mu*LO[b]+sf(t),mu*HI[b]+sf(t); l,h=(p,q) if p<=q else (q,p)
            assert l>=LO[a] and h<=HI[a]
    # nodes
    W=float(max(X[1][1],X[2][1],key=float)-min(X[1][0],X[2][0],key=float))
    sp_=max(float(HI[a]) for a in D)-min(float(LO[a]) for a in D)
    uu,ss=S['u'],S['s']; B=np.array([[float(uu[0]),float(uu[1])],[float(ss[0]),float(ss[1])]]); Bi=np.linalg.inv(B)
    zmax=int(max(abs(Bi@np.array([x,y])).max() for x in (-W,W) for y in (-sp_,sp_)))+2
    def hullov(b,c,n): return LO[b]<=HI[c]+sf(n) and LO[c]+sf(n)<=HI[b]
    def uov(b,c,n):
        un=uf(n); l=max(X[b][0],X[c][0]+un,key=float); h=min(X[b][1],X[c][1]+un,key=float); return l<h
    start=[(b,c,(i,j)) for b in D for c in D for i in range(-zmax,zmax+1) for j in range(-zmax,zmax+1)
           if (i,j)!=(0,0) and abs(float(sf((i,j))))<=sp_+1e-6 and uov(b,c,(i,j)) and hullov(b,c,(i,j))]
    # inverse of M (integer, det ±1)
    det=M[0][0]*M[1][1]-M[0][1]*M[1][0]; Mi=((M[1][1]*det,-M[0][1]*det),(-M[1][0]*det,M[0][0]*det))
    nodes=set(start); E={}; todo=list(start); uviol=0
    while todo:
        v=todo.pop(); b,c,n=v; out=[]
        for (b1,t1) in D[b]:
            for (c1,t2) in D[c]:
                mvec=(n[0]+t2[0]-t1[0],n[1]+t2[1]-t1[1]); n1=(Mi[0][0]*mvec[0]+Mi[0][1]*mvec[1],Mi[1][0]*mvec[0]+Mi[1][1]*mvec[1])
                if n1==(0,0):
                    assert b1==c1 and t1==t2; continue   # same subpiece: n must be 0 -> impossible here
                w=(b1,c1,n1)
                if not hullov(*w): continue
                if not uov(*w): uviol+=1
                out.append(w)
                if w not in nodes: nodes.add(w); todo.append(w)
        E[v]=out
    alive=set(nodes)
    while True:
        dead={v for v in alive if not any(w in alive for w in E[v])}
        if not dead: break
        alive-=dead
    al=sorted(alive,key=str); idx={v:k for k,v in enumerate(al)}
    A=sp.zeros(len(al))
    for v in al:
        for w in E[v]:
            if w in idx: A[idx[v],idx[w]]+=1
    x=sp.symbols('x'); p=sp.Poly(A.charpoly(x).as_expr(),x)
    # lambda as algebraic number: root of x^2 - tr x + det
    tr=M[0][0]+M[1][1]; lamq=sp.Poly(x**2-tr*x+det,x)
    lam_exact=max(sp.real_roots(lamq))
    # Sturm: count real roots of p in [lam, oo): must be 0 (Perron root is real) ; use exact algebraic lower endpoint
    nab=sp.Poly(p,x).count_roots(sp.nsimplify(lam_exact),None) if False else None
    # exact: p has no real root >= lam  <=> resultant-free check: count roots in [r, oo) for rational r < lam with no roots in [r, lam)
    r=sp.Rational(math.floor(float(lam)*10**9),10**9)
    assert sp.sqrt(sp.Integer(tr*tr-4*det))/2+sp.Rational(tr,2) > r
    n_above=p.count_roots(r,None)
    rho=max(abs(complex(e)) for e in np.linalg.eigvals(np.array(A.tolist(),dtype=float))) if len(al) else 0
    fac=[f for f,_ in sp.factor_list(p.as_expr())[1] if sp.degree(f,x)>1]
    # gap counts of level-k covers of each F_b
    def merge(iv):
        iv=sorted(iv,key=lambda z:float(z[0])); out=[]
        for z in iv:
            if out and z[0]<=out[-1][1]:
                if z[1]>out[-1][1]: out[-1]=(out[-1][0],z[1])
            else: out.append(z)
        return out
    C={a:[(LO[a],HI[a])] for a in D}; gaps=[]
    for k in range(K):
        newC={}
        for a in D:
            iv=[]
            for b,t in D[a]:
                for (l,h) in C[b]:
                    p_,q_=mu*l+sf(t),mu*h+sf(t); iv.append((p_,q_) if p_<=q_ else (q_,p_))
            newC[a]=merge(iv)
        C=newC; gaps.append(sum(len(C[a])-1 for a in D))
    ratios=[round(gaps[i+1]/gaps[i],4) for i in range(len(gaps)-1) if gaps[i]]
    print(f"{sub}: nodes {len(nodes)} alive {len(al)} uov-violations {uviol} rho={rho:.6f} lam={float(lam):.6f} "
          f"roots>= {float(r):.6f}: {n_above}  dim dF={math.log(rho)/math.log(float(lam)) if rho>1 else 0:.6f}  "
          f"nonlinear factors {fac}  gap counts {gaps}  ratios {ratios[-3:]}  ({time.time()-t0:.1f}s)",flush=True)
if __name__=="__main__":
    subs=[("112","21"),("122","21"),("11122","21"),("1111222","21"),("111112222","21"),("11111122222","21")]
    for sub in subs[:int(sys.argv[1]) if len(sys.argv)>1 else 6]: run(sub,K=int(sys.argv[2]) if len(sys.argv)>2 else 8)
