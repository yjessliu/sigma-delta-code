# x=4/5, gamma=1/2: number of intervals in the exact invariant slice at r = r* +- sqrt2*10^-k.
# usage: python3 fibre_fan.py R_STAR [k ...]   (R_STAR = 1/10 or 1/20; default k = 2 3)
import sys
from fractions import Fraction as F
from qsqrt import Q
from fibre_slice import run
Q.D=2
x=F(4,5); g=F(1,2)
rs=F(sys.argv[1])
for k in [int(a) for a in (sys.argv[2:] or ["2","3"])]:  # offsets sqrt2*10^-k; k=4 does not stabilise within T=3000 (slow)
    for sgn in (1,-1):
        rp=Q(rs, sgn*F(1,10**k))
        fc={}
        X,n,delta=run(x,g,rp,W=12,U=30,T=3000,verbose=False,fixcheck=fc)
        nI=sum(len(L) for L in X.values()); tot=sum(float(I[2])-float(I[0]) for L in X.values() for I in L)
        print(f"r*={rs} offset={sgn}*sqrt2*1e-{k} fixed_at={fc.get('fixed_at')} intervals={nI} length={tot:.9f} 0.72/|dr|={0.72/(2**0.5*10**-k):.0f}",flush=True)
