# Adversarial exact test of Lemma R (Lemma realize in the note) in d=2: random L in GL(2,Z) (incl. large entries, det -1),
# skewed staircase fundamental domains Gamma = P*Gamma0 (P random unimodular), rational lift a.
# Checks on a rational grid of points of Gamma: T(v) in Gamma, A v - T v in Z^2, T injective on grid, |F| finite & bounded.
import random, time
from fractions import Fraction as Fr
from math import floor
random.seed(7); t0=time.time()
def rand_unimod(maxe):
    while True:
        a,b,c,d=[random.randint(-maxe,maxe) for _ in range(4)]
        if a*d-b*c in (1,-1): return (a,b,c,d)
def inv(P): a,b,c,d=P; D=a*d-b*c; return (d*D,-b*D,-c*D,a*D)
def mul(P,v): a,b,c,d=P; return (a*v[0]+b*v[1], c*v[0]+d*v[1])
worst={'bad':0,'inst':0,'pts':0,'maxF':0}
for inst in range(300):
    k=random.randint(1,6); cuts=sorted(Fr(random.randint(1,99),100) for _ in range(k-1)); cuts=[Fr(0)]+cuts+[Fr(1)]
    gv=[Fr(random.randint(-300,300),random.choice([1,7,10])) for _ in range(k)]  # big jumps: very skewed
    def g(y):
        for i in range(k):
            if cuts[i]<=y<cuts[i+1]: return gv[i]
    P=rand_unimod(random.choice([1,3,8])); Pi=inv(P)
    L=rand_unimod(random.choice([1,2,5])); a=(Fr(random.randint(0,999),997),Fr(random.randint(0,999),991))
    def rep(v):  # representative of v mod Z^2 in Gamma
        w=mul(Pi,v); y=w[1]-floor(w[1]); x=w[0]; x=x-floor(x-g(y)); return mul(P,(x,y))
    def inG(v):
        w=mul(Pi,v); y=w[1]; return 0<=y<1 and g(y)<=w[0]<g(y)+1
    pts=[]
    for _ in range(150):
        y=Fr(random.randint(0,999),1000); x=g(y)+Fr(random.randint(0,999),1000); pts.append(mul(P,(x,y)))
    imgs=set(); Fset=set(); bad=0
    for v in pts:
        Av=mul(L,v); Av=(Av[0]+a[0],Av[1]+a[1]); Tv=rep(Av); z=(Av[0]-Tv[0],Av[1]-Tv[1])
        if not inG(Tv) or z[0].denominator!=1 or z[1].denominator!=1: bad+=1
        imgs.add(Tv); Fset.add(z)
    if len(imgs)!=len(set(pts)): bad+=1
    worst['bad']+=bad; worst['inst']+=1; worst['pts']+=len(pts); worst['maxF']=max(worst['maxF'],len(Fset))
print(worst, "runtime %.1fs"%(time.time()-t0))
