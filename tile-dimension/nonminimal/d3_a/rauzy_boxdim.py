# OBSERVED (floating point): box-counting dimension of the boundary of
# R = { sum_{k>=0} w_k a^k : w in {0,1}^N with no 111 },  a = complex root of x^3-x^2-x-1.
# Corroborates that D_0 (Kalle-Steiner, greedy tribonacci, x in [0,1/beta)) is the classical Rauzy fractal
# with boundary dimension ~1.0934 (Messaoudi 2000; Ito-Kimura 1991; Thuswaldner 2006).
import numpy as np
r = np.roots([1,-1,-1,-1]); beta = max(r.real); a = [z for z in r if z.imag>0][0]
M = np.array([[1,1,1],[1,0,0],[0,1,0]]); print("det M =", round(np.linalg.det(M)), " beta =", beta, " |a| =", abs(a))
# enumerate words of length n with no 111 (state = number of trailing 1s)
n = 22
pts = {0: np.array([0j])}  # keyed by trailing-ones state
pts = [np.array([0j]), np.array([],complex), np.array([],complex)]
for k in range(n):
    p = a**k
    new = [np.concatenate(pts), pts[0]+p, pts[1]+p]   # append 0 -> state0; append 1 from state0->1, state1->2
    pts = new
P = np.concatenate(pts); print("points:", len(P))
x, y = P.real, P.imag
tail = abs(a)**n/(1-abs(a))  # truncation error
for eps in [0.02,0.01,0.005,0.0025,0.00125]:
    i = np.floor((x - x.min())/eps).astype(int); j = np.floor((y - y.min())/eps).astype(int)
    W, H = i.max()+3, j.max()+3
    occ = np.zeros((W,H), bool); occ[i+1,j+1] = True
    # boundary cells: occupied cells with an unoccupied 4-neighbour
    b = occ & ~(np.roll(occ,1,0)&np.roll(occ,-1,0)&np.roll(occ,1,1)&np.roll(occ,-1,1))
    print(f"eps={eps}  boundary cells={b.sum()}  occupied={occ.sum()}  log-ratio dim est next")
    globals().setdefault('prev', None)
    if prev: print("   slope:", np.log(b.sum()/prev)/np.log(2))
    prev = b.sum()
print("truncation error", tail)
lam = max(np.roots([1,0,0,-2,-1]).real); print("cited value 2 log(lam)/log(beta) =", 2*np.log(lam)/np.log(beta))
