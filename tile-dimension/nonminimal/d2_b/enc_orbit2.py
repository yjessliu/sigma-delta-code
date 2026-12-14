import numpy as np
phi=(1+5**.5)/2
N=3_000_000
v0=np.array([0.3,0.2])
# vectorised over many starting points to get dense sampling
rng=np.random.default_rng(1)
V=v0+rng.uniform(-1e-3,1e-3,(3000,2))
for k in range(200):
    i=(V@np.array([1.4,0.8])>=1).astype(float)
    V=np.stack([V[:,0]+V[:,1]-i,V[:,0]],1)
acc=[]
for k in range(1000):
    i=(V@np.array([1.4,0.8])>=1).astype(float)
    V=np.stack([V[:,0]+V[:,1]-i,V[:,0]],1); acc.append(V.copy())
P=np.concatenate(acc); print(len(P))
f1=0.8*P[:,0]+0.6*P[:,1]; f2=0.6*P[:,0]+0.2*P[:,1]; ze=-P[:,0]/phi+P[:,1]
for n,f in [('f1',f1),('f2',f2),('zeta',ze)]: print(n,f.min(),f.max())
np.save('own/enc_big.npy',P[::3])
