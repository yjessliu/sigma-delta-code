# Exact check (sympy, exact in Q(sqrt5)): Jitsumatsu (NOLTA 12 (2021) 75-87) regions R1..R6, mapped to the note's
# coordinates (xi, zeta) by v = (w + (1,1))/2, w = (u_n, u_{n-1}), lie in the note's octagon (Prop. "encoder tile is an
# octagon", (alpha, theta) = (7/4, -1/4)) and in the set K of Prop. "golden maps with one cut" (alpha = phi,
# theta = 2 phi c - phi^2, c = 1/phi, 4/5, 19/20), with total area equal to the target's area.
# Command: python3 jit_exact.py   (about 1 minute)
# Expected output: four "area of union of R_i" lines (octagon, then three golden cuts), each ending with
#   "covered by target: sqrt(5)  target area: sqrt(5)",
# then the list of region vertices (floats), and "all vertex simplifications exact: True".
import sympy as sp
EXACT=[]
phi=(1+sp.sqrt(5))/2; r=sp.sqrt(2+phi)
def regions(a,th):
    f0=lambda s:(th*r+(a-phi)*s)/(1+a*phi)
    f1=lambda s,e:phi/(1+a*phi)*((th+e)*r-phi*(a-phi)*s)
    f2=lambda s,e:phi**2/(1+a*phi)*((th+e*(2-a))*r+phi**2*(a-phi)*s)
    s1=1/phi/r; s2=phi**2/r
    def quad(lo,hi,sa,sb): return [(sa,lo(sa)),(sb,lo(sb)),(sb,hi(sb)),(sa,hi(sa))]
    R=[quad(f0,lambda s:f1(s,1),-s2,-s1),quad(f0,lambda s:f1(s,1),-s1,s1),quad(f0,lambda s:f2(s,1),s1,s2),
       quad(lambda s:f2(s,-1),f0,-s2,-s1),quad(lambda s:f1(s,-1),f0,-s1,s1),quad(lambda s:f1(s,-1),f0,s1,s2)]
    return R
def to_xz(p):
    s,t=p; u=(phi*s+t)/r; v=(-s+phi*t)/r   # (u_{n-1},u_n)=P(s,t)
    v1=(v+1)/2; v2=(u+1)/2
    raw=(v1+v2/phi, v1-phi*v2); out=(sp.radsimp(sp.simplify(raw[0])), sp.radsimp(sp.simplify(raw[1])))
    for x,y in zip(raw,out): EXACT.append(sp.simplify(x-y)==0)
    return out
def S(x): return sp.radsimp(sp.simplify(x))
def area(P):
    return S(sum(P[i][0]*P[(i+1)%len(P)][1]-P[(i+1)%len(P)][0]*P[i][1] for i in range(len(P)))/2)
def clip(P,a,b,c):  # keep a*x+b*y<=c
    out=[]
    for i in range(len(P)):
        p,q=P[i],P[(i+1)%len(P)]
        fp=S(a*p[0]+b*p[1]-c); fq=S(a*q[0]+b*q[1]-c)
        if fp<=0: out.append(p)
        if (fp<0 and fq>0) or (fp>0 and fq<0):
            t=fp/(fp-fq); out.append((S(p[0]+t*(q[0]-p[0])),S(p[1]+t*(q[1]-p[1]))))
    return out
def inter(P,Q):  # Q convex, ccw
    if area(Q)<0: Q=Q[::-1]
    R=P
    for i in range(len(Q)):
        p,q=Q[i],Q[(i+1)%len(Q)]
        a=q[1]-p[1]; b=-(q[0]-p[0]); c=a*p[0]+b*p[1]
        R=clip(R,a,b,c)
        if len(R)<3: return []
    return R
def check(a,th,target,name):
    R=[[to_xz(p) for p in q] for q in regions(a,th)]
    tot=sum(abs(area(q)) for q in R)
    cover=sum(abs(area(inter(q,T))) if inter(q,T) else 0 for q in R for T in target)
    print(name,"area of union of R_i (xi,zeta coords):",S(tot)," covered by target:",S(cover),
          " target area:",S(sum(abs(area(T)) for T in target)))
# octagon: three convex trapezoids in (xi,zeta), from the exact edge lines
def lp(n1,n2,c,z):  # point with n1 v1+n2 v2=c and zeta=z, returned in (xi,zeta)
    v1,v2=sp.symbols('v1 v2'); sol=sp.solve([n1*v1+n2*v2-c, v1-phi*v2-z],[v1,v2])
    return (S(sol[v1]+sol[v2]/phi), S(z))
one,zero,mip,mp=1,0,-1/phi,-phi
Q1=[lp(3,1,1,zero),lp(4,3,5,zero),lp(4,3,5,one),lp(3,1,1,one)]
Q2=[lp(4,3,1,mip),lp(4,3,5,mip),lp(4,3,5,zero),lp(4,3,1,zero)]
Q3=[lp(4,3,1,mp),lp(3,1,2,mp),lp(3,1,2,mip),lp(4,3,1,mip)]
check(sp.Rational(7,4),sp.Rational(-1,4),[Q1,Q2,Q3],"octagon eta=(7/5,4/5):")
J=set(); [J.update(q) for q in [[to_xz(p) for p in q] for q in regions(sp.Rational(7,4),sp.Rational(-1,4))]]
print(" Jitsumatsu region vertices:",sorted({(float(x),float(z)) for x,z in J}))
for c in [1/phi, sp.Rational(4,5), sp.Rational(19,20)]:
    a=S(phi*c-1)
    K=[[(a,mp),(phi*a,mp),(phi*a,0),(a,0)],[(phi*a,mp),(phi*a+1/phi,mp),(phi*a+1/phi,1),(phi*a,1)],
       [(phi*a+1/phi,mip),(a+1,mip),(a+1,1),(phi*a+1/phi,1)]]
    K=[[(S(x),S(z)) for x,z in q] for q in K if abs(area(q))!=0]
    check(phi,S(2*phi*c-phi**2),K,"goldencut c=%s:"%c)
print("all vertex simplifications exact:", all(EXACT))
