# Fan diagnostic at a RATIONAL fibre r0 (OBSERVED level: generous box, not a proven bound for general x,gamma).
# X = fixed point of Mbar-iteration from a box (exact Fractions). For each torus circle, projection multiplicity of X;
# on arcs of multiplicity exactly 2, test whether the P-step plane return (P = torus period) swaps the two lifts.
import sys
from fractions import Fraction as F
from math import gcd
def setup(x,g):
    a=x+1; delta=F(gcd(a.numerator,2*a.denominator),a.denominator)
    n=int(2/delta); jp=int((x-1)/delta); jm=int((x+1)/delta); return delta,n,jp,jm
def outer(x,g,r,W,U,kmax):
    delta,n,jp,jm=setup(x,g)
    js=[j for j in range(-20000,20000) if -W<=r+j*delta<=W]
    X={j:[(F(-U),F(U))] for j in js}
    def merge(L):
        L=sorted(L); out=[]
        for a,b in L:
            if out and a<=out[-1][1]: out[-1]=(out[-1][0],max(b,out[-1][1]))
            else: out.append((a,b))
        return out
    for k in range(kmax):
        Y={}
        for j,L in X.items():
            w=r+j*delta; tau=-(w+x)/g
            for lo,hi in L:
                if hi>=tau: j2=j+jp; sh=r+j2*delta; Y.setdefault(j2,[]).append((max(lo,tau)+sh,hi+sh))
                if lo<=tau: j2=j+jm; sh=r+j2*delta; Y.setdefault(j2,[]).append((lo+sh,min(hi,tau)+sh))
        Y={j:merge(L) for j,L in Y.items()}
        if Y==X: return X,k
        X=Y
    return X,None
def M(x,g,r,delta,jp,jm,j,u):
    w=r+j*delta
    if w+g*u+x>=0: j2=j+jp
    else: j2=j+jm
    return j2,u+r+j2*delta
def analyse(x,g,r,W=20,U=200,kmax=20000,verbose=False):
    x=F(x);g=F(g);r=F(r)
    delta,n,jp,jm=setup(x,g)
    X,k=outer(x,g,r,W,U,kmax)
    if k is None: return None
    # torus rotation after n steps: rho = n*r + const mod 2 -> period
    # compute P numerically: smallest m*n such that S^(m n) = id on torus: rho*m in 2Z
    j0=min(X); u0=X[j0][0][0]
    # rho from formula: S_r^n rotates by n*r + delta*sum_{k=1..n}(i + k*jp) ... compute directly on torus
    i=0; th=F(0)
    for s in range(n):
        i=(i+jp)%n; th=th+r+i*delta
    rho=th%2
    b=1
    while (rho*b)%2!=0: b+=1
    P=n*b
    tot=sum(bb-a for L in X.values() for a,bb in L)
    res={'len':tot,'2n':2*n,'P':P,'swap':F(0),'partial':F(0),'noswap':F(0),'other2':F(0),'m3':F(0),'arcs':[]}
    for cls in range(n):
        pts=set([F(0),F(2)]); segs=[]
        for j,L in X.items():
            if j%n!=cls: continue
            for a,bb in L:
                lo=a
                while lo<bb:
                    base=(lo//2)*2; hi=min(bb,base+2); segs.append((lo-base,hi-base,j,base)); pts.add(lo-base); pts.add(hi-base); lo=hi
        Pp=sorted(pts)
        for p,q in zip(Pp,Pp[1:]):
            cov=[(j,base) for a,bb,j,base in segs if a<=p and q<=bb and a<bb]
            if len(cov)>=3: res['m3']+=q-p
            if len(cov)<2: continue
            mid=(p+q)/2
            lifts=[(j,base+mid) for j,base in cov]
            perm=[]
            for l in lifts:
                z=l
                for s in range(P): z=M(x,g,r,delta,jp,jm,z[0],z[1])
                perm.append(lifts.index(z) if z in lifts else -1)
            if -1 in perm: res['other2']+=q-p
            elif all(perm[k]==k for k in range(len(perm))): res['noswap']+=q-p
            else:
                res['arcs'].append((cls,p,q,len(cov),tuple(perm)))
                if all(perm[k]!=k for k in range(len(perm))): res['swap']+=q-p   # derangement: no lift fixed
                else: res['partial']+=q-p
    return res
if __name__=="__main__":
    x=F(sys.argv[1]); g=F(sys.argv[2]); qmax=int(sys.argv[3])
    delta,n,jp,jm=setup(x,g)
    seen=set()
    for q in range(1,qmax+1):
        for a in range(0,q):
            r=F(a,q)
            if r>=delta or r in seen: continue
            seen.add(r)
            R=analyse(x,g,r)
            if R is None: print(f"r0={r}: no fixed point"); continue
            print(f"r0={str(r):6s} P={R['P']:4d} len(X)={float(R['len']):7.3f} (2n={R['2n']}) derange-arcs={float(R['swap']):.3f} partial={float(R['partial']):.3f} noswap2={float(R['noswap']):.3f} other2={float(R['other2']):.3f} mult>=3={float(R['m3']):.3f}",flush=True)
