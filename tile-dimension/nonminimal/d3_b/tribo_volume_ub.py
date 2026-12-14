# Rigorous-in-structure UPPER bound on lambda_3(K), K = cl(X^) (greedy tribonacci natural extension), to show m < 2.
# K ⊂ {x v1 - y : x in [0,1], y in D0}, D0 = Lam(R), R = {sum_{k>=0} e_k b2^k : no 111}. So lambda_3(K) <= J * area(R),
# J = |det[v1, Lam(1), Lam(i)]|. R ⊂ U_w ( p_w + b2^n R ), w over no-111 words of length n, and R ⊂ B(0, r0),
# r0 = sum |b2|^k = 1/(1-|b2|). So R ⊂ U_w B(p_w, |b2|^n r0). Upper bound for area: number of grid cells (side h) meeting
# the dilated set, counted by marking every cell within ceil(rad/h)+1 cells of each p_w (over-covers each disk), times h^2.
# Floating error in p_w (~1e-13) is far below h; the +1 cell margin absorbs it.
import numpy as np, time
t0=time.time()
r=np.roots([1,-1,-1,-1]); b=max(r.real); a=[z for z in r if z.imag>0][0]
B=np.array([[z**2,z,1] for z in [b,a,np.conj(a)]]).T; nu=np.linalg.solve(B,np.array([1,0,0],complex)); V=B*nu
v1=V[:,0].real; v2=V[:,1]; Lam=lambda z: 2*np.real(z*v2)
J=abs(np.linalg.det(np.column_stack([v1,Lam(1),Lam(1j)])))
n=26
# points p_w by state (number of trailing 1s: 0,1,2)
pts=[np.array([0j]),np.array([],complex),np.array([],complex)]
for k in range(n):
    p=a**k; pts=[np.concatenate(pts),pts[0]+p,pts[1]+p]
P=np.concatenate(pts); r0=1/(1-abs(a)); rad=abs(a)**n*r0
for h in [0.01,0.005]:
    m=int(np.ceil(rad/h))+1
    x0=P.real.min()-rad-2*h; y0=P.imag.min()-rad-2*h
    i=np.floor((P.real-x0)/h).astype(int); j=np.floor((P.imag-y0)/h).astype(int)
    occ=np.zeros((i.max()+m+3,j.max()+m+3),bool); occ[i+m,j+m]=True
    # dilate by m cells in each direction (square dilation ⊇ disk of radius rad around each point)
    from numpy.lib.stride_tricks import sliding_window_view
    pad=np.pad(occ,m); dil=sliding_window_view(pad,(2*m+1,2*m+1)).any(axis=(2,3))
    ub=dil.sum()*h*h
    print(f"n={n} #pts={len(P)} rad={rad:.2e} h={h}: area(R) <= {ub:.4f};  lambda_3(K) <= J*area = {J*ub:.4f}")
print("J =",J,"runtime %.1fs"%(time.time()-t0))
