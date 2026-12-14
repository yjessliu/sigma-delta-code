# Exact slice at r = rstar + c*sqrt2 for x=4/5, gamma=1/2 (box |w| <= W, |u| <= U, not proved to contain K); prints the
# endpoints as (intercept, slope) grouped, and the number of intervals. Usage: python3 comb.py RSTAR C W U
import sys
from fractions import Fraction as F
from qsqrt import Q
from slice import run
Q.D=2
x=F(4,5); g=F(1,2)
rstar=F(sys.argv[1]) if len(sys.argv)>1 else F(1,10)
c=F(sys.argv[2]) if len(sys.argv)>2 else F(1,200)
W=int(sys.argv[3]) if len(sys.argv)>3 else 12
U=int(sys.argv[4]) if len(sys.argv)>4 else 30
r=Q(rstar,c)
fc={}
X,n,delta=run(x,g,r,W=W,U=U,T=20000,verbose=False,fixcheck=fc)
print("fixed_at",fc.get('fixed_at'),"t=",float(c)*2**.5)
def lab(p):  # value = a + b sqrt2 ; t = c sqrt2 ; slope = b/c ; intercept a
    return (p.a, p.b/c)
tot=0;nI=0
for k in sorted(X):
    L=X[k]; w=float(r+k*delta)
    eps=[]
    for I in L:
        eps.append(('[',)+lab(I[0])); eps.append((']',)+lab(I[2])); nI+=1; tot+=float(I[2])-float(I[0])
    # group runs with same intercept
    groups=[]
    for e in eps:
        if groups and groups[-1][0]==e[1]: groups[-1][1].append((e[0],e[2]))
        else: groups.append([e[1],[(e[0],e[2])]])
    s=[]
    for a,lst in groups:
        sl=[str(b)+o for o,b in lst]
        if len(sl)>6: sl=sl[:3]+['..']+sl[-3:]+[f'(#{len(sl)})']
        s.append(f"@{a}: "+" ".join(sl))
    print(f"j={k} w0={float(rstar+k*delta):.2f} :: "+" || ".join(s))
print("intervals",nI,"length",tot)
