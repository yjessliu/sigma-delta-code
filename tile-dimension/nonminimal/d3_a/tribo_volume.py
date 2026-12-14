# OBSERVED (floating point): volume of the Kalle-Steiner natural extension domain X^ (greedy tribonacci), in the
# coordinates of GT's map T(v)=Mv - a e1. GT20 Thm 3.1: vol = multiplicity m (an integer). Expect m = 1.
# vol(X^) = |det[v1, Lam(1), Lam(i)]| * area(R) * I,  I = int_0^1 (area D_x / area D_0) dx
#   D_x = D_0 (x<1/b), {w not ending 11} (1/b<=x<b-1), {w ending 0} (x>=b-1); area ratios 1, 1/b+1/b^2, 1/b.
import numpy as np
r=np.roots([1,-1,-1,-1]); b=max(r.real); a=[z for z in r if z.imag>0][0]
M=np.array([[1,1,1],[1,0,0],[0,1,0]],float)
# eigenvectors v_j = nu_j (beta_j^2, beta_j, 1), sum = e1
B=np.array([[z**2,z,1] for z in [b,a,np.conj(a)]]).T  # columns
nu=np.linalg.solve(B, np.array([1,0,0],complex)); V=B*nu
v1=V[:,0].real; v2=V[:,1]
assert np.allclose(M@V[:,1], a*V[:,1])
Lam=lambda z: 2*np.real(z*v2)
J=abs(np.linalg.det(np.column_stack([v1,Lam(1),Lam(1j)])))
# area of R by fine grid occupancy of a long-word point cloud, with interior/boundary correction
n=24; pts=[np.array([0j]),np.array([],complex),np.array([],complex)]
for k in range(n):
    p=a**k; pts=[np.concatenate(pts),pts[0]+p,pts[1]+p]
P=np.concatenate(pts)
for eps in [0.02,0.01,0.005]:
    i=np.floor((P.real-P.real.min())/eps).astype(int); j=np.floor((P.imag-P.imag.min())/eps).astype(int)
    occ=np.zeros((i.max()+3,j.max()+3),bool); occ[i+1,j+1]=True
    bd=occ&~(np.roll(occ,1,0)&np.roll(occ,-1,0)&np.roll(occ,1,1)&np.roll(occ,-1,1))
    area=(occ.sum()-bd.sum()/2)*eps**2
    I=(1/b)+(b-1-1/b)*(1/b+1/b**2)+(2-b)*(1/b)
    print(f"eps={eps} area(R)~{area:.4f}  vol(X^)~{J*area*I:.4f}")
print("|det M|_H| =",abs(a)**2,"=1/beta",1/b)
