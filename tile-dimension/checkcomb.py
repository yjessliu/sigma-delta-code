# Exact check of the comb law (theorem "the fan", part (b)) at x=4/5, gamma=1/2, r = 1/10 + t, t = c*sqrt(D) irrational.
# K_r computed EXACTLY: box iteration from the box B = [-15/2,51/10] x [-140,60] (contains K by the lemma "a box containing K") until an exact
# fixed point X = Mbar(X) (then X = K_r: X ⊇ K_r since B ⊇ K; nondegenerate pieces of X lie in K_r by the lemma "fixed sets").
# Prediction (heights y = u - c on the L or H lift at torus position i, kappa <= y <= 0.7-kappa):
#   t>0: lift L  iff  floor((y/t - (i-2))/10) even ;  t<0: lift L iff floor(((0.7-y)/|t| - (i-1))/10) odd.
import sys, random
from fractions import Fraction as F
from qsqrt import Q
from slice import run
x=F(4,5); g=F(1,2)
LIFT={0:((-5,F(1,5)),(5,F(1,5))),1:((-6,F(-9,10)),(4,F(11,10)))}
cyc=[(-5,F(1,5)),(-6,F(-9,10)),(3,F(-1,5)),(2,F(3,10)),(1,F(3,5)),(0,F(7,10)),(-1,F(3,5)),(-2,F(3,10)),(-3,F(-1,5)),(-4,F(-9,10))]
for i in range(2,10):
    j,c=cyc[i]; LIFT[i]=((j,c),(j,c+2))
def predicted(i,t,kap,sgn,D):
    # return exact list of L-intervals in heights [kap, 0.7-kap] (as Q numbers), t = Q(0,cc)
    lo=Q(kap); hi=Q(F(7,10)-kap)
    out=[]
    if sgn>0:
        # L iff y in t*(i-2) + [20k t, 20k t+10t)
        k=0
        while True:
            a=t*(i-2)+t*(20*k); b=a+t*10
            if a>hi: break
            A=a if a>lo else lo; B=b if b<hi else hi
            if A<B: out.append((A,B))
            k+=1
    else:
        at=-t  # |t|
        # L iff (0.7-y)/|t| - (i-1) in [10+20m, 20+20m)  <=>  y in (0.7 - (i-1+20+20m)|t|, 0.7 - (i-1+10+20m)|t|]
        m=0
        while True:
            b=Q(F(7,10))-at*(i-1+10+20*m); a=Q(F(7,10))-at*(i-1+20+20*m)
            if b<lo: break
            A=a if a>lo else lo; B=b if b<hi else hi
            if A<B: out.append((A,B))
            m+=1
        out.reverse()
    return out
def clip(L,c,kap):
    lo=Q(kap); hi=Q(F(7,10)-kap); out=[]
    for I in L:
        a=I[0]-c; b=I[2]-c
        A=a if a>lo else lo; B=b if b<hi else hi
        if A<B: out.append((A,B))
    return out
def complement(L,kap):
    lo=Q(kap); hi=Q(F(7,10)-kap); out=[]; cur=lo
    for a,b in L:
        if cur<a: out.append((cur,a))
        cur=b
    if cur<hi: out.append((cur,hi))
    return out
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
D=int(sys.argv[2]) if len(sys.argv)>2 else 2
ntests=int(sys.argv[3]) if len(sys.argv)>3 else 4
Q.D=D
kap=F(1,20)
for trial in range(ntests):
    sgn=random.choice([1,-1])
    cc=F(random.randint(1,400),100000)*sgn   # |t| = cc*sqrt(D) in about (1e-5,6e-3)*sqrt(D)
    t=Q(0,cc); r=Q(F(1,10),cc)
    fc={}
    X,n,delta=run(x,g,r,W=F(15,2),U=140,T=40000,verbose=False,fixcheck=fc)
    # NOTE slice.run uses |w|<=W and |u|<=U; W=7.5 covers [-7.5,5.1], U=140 covers [-140,60].
    ok=fc.get('fixed_at') is not None
    bad=0; nchk=0
    for i in range(10):
        (jL,cL),(jH,cH)=LIFT[i]
        actL=clip(X.get(jL,[]),Q(cL),kap); actH=clip(X.get(jH,[]),Q(cH),kap)
        pre=predicted(i,t,kap,sgn,D)
        nchk+=1
        if [(a,b) for a,b in actL]!=pre: bad+=1; print("  L mismatch i=",i)
        if [(a,b) for a,b in actH]!=complement(pre,kap): bad+=1; print("  H mismatch i=",i)
    print(f"trial {trial}: t={float(t):.6f} fixed_at={fc.get('fixed_at')} certificate={ok} positions={nchk} mismatches={bad} Lteeth(i=4)={len(predicted(4,t,kap,sgn,D))}",flush=True)
