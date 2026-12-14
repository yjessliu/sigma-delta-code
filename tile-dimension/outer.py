# Exact outer approximation X_k = Mbar^k(B ∩ F_r) of K ∩ F_r at a RATIONAL fibre r (x=4/5, gamma=1/2 default).
# B = box w in [WL,WH], u in [UL,UH] (must contain K; see the lemma "a box containing K"). Closed intervals, both branches at threshold.
import sys
from fractions import Fraction as F
from math import gcd
x=F(4,5); g=F(1,2)
def run(r, WL, WH, UL, UH, kmax, x=x, g=g, report=()):
    a=x+1; delta=F(gcd(a.numerator,2*a.denominator),a.denominator)
    jp=int((x-1)/delta); jm=int((x+1)/delta)
    js=[j for j in range(-5000,5000) if WL<=r+j*delta<=WH]
    X={j:[(F(UL),F(UH))] for j in js}
    def merge(L):
        L=sorted(L); out=[]
        for a,b in L:
            if out and a<=out[-1][1]:
                if b>out[-1][1]: out[-1]=(out[-1][0],b)
            else: out.append((a,b))
        return out
    hist=[]
    for k in range(1,kmax+1):
        Y={}
        for j,L in X.items():
            w=r+j*delta; tau=-(w+x)/g
            for lo,hi in L:
                if hi>=tau:
                    j2=j+jp; sh=r+j2*delta
                    Y.setdefault(j2,[]).append((max(lo,tau)+sh,hi+sh))
                if lo<=tau:
                    j2=j+jm; sh=r+j2*delta
                    Y.setdefault(j2,[]).append((lo+sh,min(hi,tau)+sh))
        Y={j:merge(L) for j,L in Y.items()}
        if Y==X:
            return k,X,True
        X=Y
        if k in report:
            print(k, float(sum(b-a for L in X.values() for a,b in L)), sum(len(L) for L in X.values()),flush=True)
    return kmax,X,False
if __name__=="__main__":
    r=F(sys.argv[1]); kmax=int(sys.argv[2])
    k,X,fixed=run(r,F(-15,2),F(51,10),F(-140),F(60),kmax,report=set(range(0,kmax+1,200)))
    print("k",k,"fixed",fixed,"length",float(sum(b-a for L in X.values() for a,b in L)))
    for j in sorted(X):
        print(j, float(r+j*F(1,5)), [(str(a),str(b)) for a,b in X[j]])
