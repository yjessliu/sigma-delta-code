# Adversarial checks for the proofs in the note (counts and worst cases printed).
import numpy as np, random
from fractions import Fraction as Fr
rng=np.random.default_rng(1); random.seed(1)
# ---------- P4: tribonacci map T(v)=Mv - a e1, a = [l(v) >= 1/beta] -------------------------------
r=np.roots([1,-1,-1,-1]); b=max(r.real); al=[z for z in r if z.imag>0][0]
M=np.array([[1,1,1],[1,0,0],[0,1,0]],float)
B=np.array([[z**2,z,1] for z in [b,al,np.conj(al)]]).T; nu=np.linalg.solve(B,np.array([1,0,0],complex)); V=B*nu
v1=V[:,0].real; v2=V[:,1]
Pinv=np.linalg.inv(np.column_stack([v1,(2*V[:,1]).real,(2*V[:,1]).imag]))
ell=lambda v: (Pinv@v)[0]
print("ell(e1) =",ell(np.array([1.,0,0])), " ell(M x)/ell(x) for random x:",
      max(abs(ell(M@x)/ell(x)-b) for x in rng.normal(size=(1000,3))))
def rand_seq(n):  # random 0-1 word with no 111, generated left to right
    s=[];
    while len(s)<n:
        c=random.randint(0,1)
        if c==1 and len(s)>=2 and s[-1]==1 and s[-2]==1: c=0
        s.append(c)
    return s
def psi(u,k0):  # u list, position k0 is index of u_1 ; psi = (.u1u2..) v1 - sum_{k<=0} Phi(u_k) M^{-k}
    x=sum(u[k0+j]*b**-(j+1) for j in range(len(u)-k0))
    y=sum(u[k0-1-j]*2*np.real(al**j*v2) for j in range(k0))
    return x*v1 - y
worst=0; digit_bad=0; N=3000
for t in range(N):
    u=rand_seq(140); k0=70
    p=psi(u,k0); q=psi(u,k0+1)
    a=1 if ell(p)>=1/b else 0
    if a!=u[k0]: digit_bad+=1
    worst=max(worst, np.max(abs((M@p - a*np.array([1.,0,0])) - q)))
print(f"P4: {N} random points of X^: half-space digit != u_1 in {digit_bad} cases; max |T psi(u) - psi(shift u)| = {worst:.2e}")
# ---------- P1: Lemma R on the chirp tile, S = translation by a --------------------------------------
f=lambda u: (u/4)*np.sin(u**-3.0) if u>0 else 0.0
aa=np.array([np.sqrt(2)-1, np.sqrt(3)-1])
def rep(v):  # representative of v mod Z^2 in Gamma_f, coordinates (w,u)
    w,u=v; n=np.floor(u); u-=n; w=w-n*0; m=np.floor(w-f(u)); return np.array([w-m,u])
def inG(v): w,u=v; return 0<=u<1 and f(u)<=w<f(u)+1
bad=0; N=20000
for t in range(N):
    u=rng.random(); w=f(u)+rng.random(); v=np.array([w,u])
    Tv=rep(v+aa)
    z=v+aa-Tv
    if not inG(Tv) or np.max(abs(z-np.round(z)))>1e-9: bad+=1
print(f"P1: {N} random points of Gamma_f: T(v) outside Gamma_f or non-integer jump in {bad} cases")
# ---------- P2/Prop M: exact bijection on a rational grid ------------------------------------------
a1,a2=Fr(3,7),Fr(5,11)   # rational stand-in for the translation (bijectivity is algebraic)
F=lambda w,u: w < Fr(1,2)+ (u-Fr(1,2))**3   # a region below a curve inside Q0
def frac(x): return x - (x.numerator//x.denominator)
def T(v):
    w,u=v; r=(frac(w+a1),frac(u+a2)); inQ0 = w<1
    base = (w,u) if inQ0 else (w-1,u)
    first = (inQ0 and F(*base)) or ((not inQ0) and not F(*base))
    return r if first else (r[0]+1,r[1])
G=[(Fr(i,13),Fr(j,13)) for i in range(26) for j in range(13)]
img=[T(v) for v in G]
print("Prop M: grid points",len(G)," distinct images",len(set(img))," all in Gamma:",all(0<=x<2 and 0<=y<1 for x,y in img))
