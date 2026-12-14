# Claim (C): exact verification that the octagon P is T_eta-invariant (eta=(1.4,0.8)), area 1, Z^2-tile.
import sys,time; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from q5 import *
t0=time.time()
F=Fr
# coordinates: v=(x,y). zeta = -x/phi + y (stable coord, constant along unstable dir (phi,1))
ze=lambda p: -p[0]*IPHI+p[1]
f1=lambda p: F(4,5)*p[0]+F(3,5)*p[1]
f2=lambda p: F(3,5)*p[0]+F(1,5)*p[1]
def meet(A,B):
    # lines given as (a,b,c): a x + b y = c, coefficients Q5
    (a1,b1,c1),(a2,b2,c2)=A,B
    d=a1*b2-a2*b1; return ((c1*b2-c2*b1)/d,(a1*c2-a2*c1)/d)
ZL=lambda c:(-IPHI,Q5(1),q(c)); F1=lambda c:(Q5(F(4,5)),Q5(F(3,5)),q(c)); F2=lambda c:(Q5(F(3,5)),Q5(F(1,5)),q(c))
z0,z1,z2,z3=-IPHI,Q5(0),H,Q5(1)      # -1/phi, 0, 1/phi^2, 1
Q1=[meet(ZL(z0),F2(F(1,5))),meet(ZL(z0),F1(1)),meet(ZL(z1),F1(1)),meet(ZL(z1),F2(F(1,5)))]
Q2=[meet(ZL(z1),F1(F(1,5))),meet(ZL(z1),F1(1)),meet(ZL(z2),F1(1)),meet(ZL(z2),F1(F(1,5)))]
Q3=[meet(ZL(z2),F1(F(1,5))),meet(ZL(z2),F2(F(2,5))),meet(ZL(z3),F2(F(2,5))),meet(ZL(z3),F1(F(1,5)))]
def area(poly):
    s=Q5(0)
    for i in range(len(poly)):
        x1,y1=poly[i]; x2,y2=poly[(i+1)%len(poly)]; s=s+x1*y2-x2*y1
    return s/2
def ccw(poly): return poly if area(poly).sign()>0 else poly[::-1]
Q1,Q2,Q3=ccw(Q1),ccw(Q2),ccw(Q3)
oct_=[Q1[0],Q1[1],Q1[2],Q2[2],Q3[1],Q3[2],Q3[3],Q2[0],Q1[3]]
print("octagon vertices (x,y):")
for p in [Q1[0],Q1[1],Q1[2],Q2[2],Q3[1],Q3[2],Q3[3],Q3[0],Q2[0],Q1[3]]: print("  ",p,(round(float(p[0]),6),round(float(p[1]),6)))
A=area(Q1)+area(Q2)+area(Q3); print("area P =",A)
assert A==1
def clip(poly,a,b,c):  # keep a x + b y <= c
    out=[]; n=len(poly)
    for i in range(n):
        P_,Q_=poly[i],poly[(i+1)%n]
        fp=a*P_[0]+b*P_[1]-c; fq=a*Q_[0]+b*Q_[1]-c
        if fp.sign()<=0: out.append(P_)
        if fp.sign()*fq.sign()<0:
            t=fp/(fp-fq); out.append((P_[0]+t*(Q_[0]-P_[0]),P_[1]+t*(Q_[1]-P_[1])))
    # remove duplicates
    res=[]
    for p in out:
        if not res or not (res[-1][0]==p[0] and res[-1][1]==p[1]): res.append(p)
    if len(res)>1 and res[0][0]==res[-1][0] and res[0][1]==res[-1][1]: res.pop()
    return res
def cvx_inter(P_,Qp):
    R=P_
    n=len(Qp)
    for i in range(n):
        (x1,y1),(x2,y2)=Qp[i],Qp[(i+1)%n]
        # inside = left of edge (ccw): (x2-x1)(y-y1)-(y2-y1)(x-x1)>=0  <=> (y2-y1)x-(x2-x1)y <= (y2-y1)x1-(x2-x1)y1
        R=clip(R,y2-y1,-(x2-x1),(y2-y1)*x1-(x2-x1)*y1)
        if len(R)<3: return []
    return R
eta=(Q5(F(7,5)),Q5(F(4,5)))
Tmap=[lambda p:(p[0]+p[1],p[0]), lambda p:(p[0]+p[1]-1,p[0])]
pieces=[]
for Qk in (Q1,Q2,Q3):
    for i in (0,1):
        R=clip(Qk,eta[0],eta[1],Q5(1)) if i==0 else clip(Qk,-eta[0],-eta[1],Q5(-1))
        if len(R)>=3:
            img=ccw([Tmap[i](p) for p in R]); pieces.append(img)
print("image pieces:",len(pieces))
tot=sum((area(p) for p in pieces),Q5(0)); print("sum of image areas",tot)
# containment: area(img ∩ P) = area(img) for each, via the 3 convex parts
for p in pieces:
    ai=sum((area(cvx_inter(p,Qk)) if cvx_inter(p,Qk) else Q5(0) for Qk in (Q1,Q2,Q3)),Q5(0))
    assert ai==area(p), (ai,area(p))
# pairwise overlaps
for i in range(len(pieces)):
    for j in range(i+1,len(pieces)):
        I=cvx_inter(pieces[i],pieces[j]); assert not I or area(I)==0
print("images inside P, pairwise null overlaps, total area 1 => T(P)=P up to null set (closed: equality)")
# Z^2 tiling check: P ∩ (P+n) null for n != 0
cnt=0
for nx in range(-3,4):
    for ny in range(-3,4):
        if (nx,ny)==(0,0): continue
        for A_ in (Q1,Q2,Q3):
            for B_ in (Q1,Q2,Q3):
                Bn=[(p[0]+nx,p[1]+ny) for p in B_]
                I=cvx_inter(A_,Bn); assert not I or area(I)==0
                cnt+=1
print("Z^2 translates: %d convex pairs checked, all null overlaps; area 1 => exact 1-tile"%cnt)
print("time %.2fs"%(time.time()-t0))
