# For rational x and gamma: the identity-return fibre r* (torus return after n steps = identity) and the half-turn
# fibre; fan diagnostic there (fanscan.analyse, exact) and exact interval counts on irrational fibres r*+-c*sqrt2
# (Q(sqrt2), box iteration to an exact fixed point; box |w|<=W, |u|<=U generous, NOT a proven bound: OBSERVED).
import sys
from fractions import Fraction as F
from fanscan import analyse, setup
from qsqrt import Q
from slice import run
Q.D=2
def rho0(x,g):
    delta,n,jp,jm=setup(x,g); i=0; th=F(0)
    for s in range(n):
        i=(i+jp)%n; th=th+F(0)+i*delta
    return th%2, n, delta
def count(x,g,r0,c,W,U):
    fc={}
    X,n,delta=run(x,g,Q(r0,c),W=W,U=U,T=60000,verbose=False,fixcheck=fc)
    return sum(len(L) for L in X.values()), fc.get('fixed_at')
xs=[F(s) for s in sys.argv[2].split(',')]; g=F(sys.argv[1]); W=int(sys.argv[3]) if len(sys.argv)>3 else 12; U=int(sys.argv[4]) if len(sys.argv)>4 else 40
for x in xs:
    c0,n,delta=rho0(x,g)
    rstar=((-c0)%2)/n % delta; rhalf=((1-c0)%2)/n % delta
    out=[]
    for name,r in (("id",rstar),("half",rhalf)):
        R=analyse(x,g,r,W=W,U=U)
        if R is None: out.append(f"{name} r={r}: no fixed pt"); continue
        cs=[]
        for c in (F(1,200),F(-1,200),F(1,800),F(-1,800)):
            nI,fa=count(x,g,r,c,W,U); cs.append(f"{nI}" + ("" if fa else "?"))
        out.append(f"{name} r={r} P={R['P']} len={float(R['len']):.3f}/{R['2n']} derange={float(R['swap']):.3f} partial={float(R['partial']):.3f} noswap={float(R['noswap']):.3f} m3={float(R['m3']):.3f} counts(+-c/200,+-c/800)={','.join(cs)}")
    print(f"x={x} gamma={g} n={n}: "+" | ".join(out),flush=True)
