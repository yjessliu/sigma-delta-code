# Structure of the exact outer approximation X ⊇ K_{1/10} (x=4/5, gamma=1/2): projection multiplicity on each torus
# circle, the tube T / small band S split, and invariance M̄(T)=T, M̄(S)⊂S at t=0.  Exact Fractions.
from fractions import Fraction as F
from outer import run
r=F(1,10); d=F(1,5); x=F(4,5); g=F(1,2)
k,X,fixed=run(r,F(-15,2),F(51,10),F(-140),F(60),5000)
print("fixed point after",k,"steps:",fixed)
# multiplicity on circle class c = j mod 10, coordinate u mod 2
for cls in range(10):
    pts=set([F(0),F(2)]); segs=[]
    for j,L in X.items():
        if j%10!=cls: continue
        for a,b in L:
            # split [a,b] into pieces mod 2
            lo=a
            while lo<b:
                base=(lo//2)*2; hi=min(b,base+2)
                segs.append((lo-base,hi-base)); pts.add(lo-base); pts.add(hi-base); lo=hi
    P=sorted(pts); mult=[]
    for p,q in zip(P,P[1:]):
        m=sum(1 for a,b in segs if a<=p and q<=b and a<b)
        mult.append((p,q,m))
    # compress
    comp=[]
    for p,q,m in mult:
        if comp and comp[-1][2]==m and comp[-1][1]==p: comp[-1]=(comp[-1][0],q,m)
        else: comp.append((p,q,m))
    print("class",cls,"  ".join(f"[{p},{q}]:{m}" for p,q,m in comp))
T={-6:[(F(-9,10),F(-1,5))],-5:[(F(-11,10),F(9,10))],-4:[(F(-9,10),F(9,5))],-3:[(F(-1,5),F(5,2))],-2:[(F(3,10),F(3))],
   -1:[(F(3,5),F(33,10))],0:[(F(7,10),F(17,5))],1:[(F(3,5),F(33,10))],2:[(F(3,10),F(3))],3:[(F(-1,5),F(5,2))],
   4:[(F(-1,5),F(9,5))],5:[(F(1,5),F(9,10))]}
def img(S):
    out={}
    for j,L in S.items():
        w=r+j*d; tau=-(w+x)/g
        for lo,hi in L:
            if hi>=tau: j2=j-1; sh=r+j2*d; out.setdefault(j2,[]).append((max(lo,tau)+sh,hi+sh))
            if lo<=tau: j2=j+9; sh=r+j2*d; out.setdefault(j2,[]).append((lo+sh,min(hi,tau)+sh))
    return {j:merge(L) for j,L in out.items()}
def merge(L):
    L=sorted(L); out=[]
    for a,b in L:
        if out and a<=out[-1][1]: out[-1]=(out[-1][0],max(b,out[-1][1]))
        else: out.append((a,b))
    return out
def sub(A,B):  # is A ⊂ B (dicts of interval lists)
    for j,L in A.items():
        for a,b in L:
            if not any(c<=a and b<=e for c,e in B.get(j,[])): return False
    return True
S={j:[I for I in L if not any(c<=I[0] and I[1]<=e for c,e in T.get(j,[]))] for j,L in X.items()}
S={j:L for j,L in S.items() if L}
print("T subset X:",sub(T,X)," X = T ∪ S:", all(sorted(X[j])==sorted(T.get(j,[])+S.get(j,[])) for j in X))
print("S:",{j:[(str(a),str(b)) for a,b in L] for j,L in S.items()})
print("Mbar(T)==T:",img(T)=={j:merge(L) for j,L in T.items()}, " Mbar(S) ⊂ S:",sub(img(S),S))
print("dist(T,S) per line:",min(min(abs(a-e),abs(c-b)) for j in S for a,b in S[j] for c,e in T.get(j,[])) if S else None)
