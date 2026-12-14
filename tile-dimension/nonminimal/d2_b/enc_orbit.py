import numpy as np
from scipy.spatial import ConvexHull
eta=np.array([1.4,0.8]); N=400000
v=np.array([0.3,0.2]); P=np.empty((N,2))
for k in range(N+1000):
    i=0 if eta@v<1 else 1
    v=np.array([v[0]+v[1]-i, v[0]])
    if k>=1000: P[k-1000]=v
h=ConvexHull(P); print("hull area",h.volume); print(np.round(P[h.vertices],4))
print("bbox",P.min(0),P.max(0))
# eigen coords: u along phi-eigvec? left eigvecs of L=[[1,1],[1,0]]
phi=(1+5**.5)/2
U=P[:,0]*phi+P[:,1]  # check: left eigvec for phi: (phi,1)L = (phi+1, phi)=phi(phi,1)
S=P[:,0]*(-1/phi)+P[:,1]
np.save('own/enc_pts.npy',P[:100000])
