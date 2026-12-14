# Cross-check for the zone-Z lemma: the Zm affine formula vs single-fibre exact fixed sets at sample r (0<|r|<=1/200).
from fractions import Fraction as F
from outer import run
Z={-5:[(-1,-1,0,9)],-4:[(-1,8,1,8)],-3:[(F(-1,5),7,F(9,5),7)],-2:[(F(2,5),6,F(12,5),6)],-1:[(F(4,5),5,F(14,5),5)],
   0:[(1,4,3,4)],1:[(1,3,3,3)],2:[(F(4,5),2,F(14,5),2)],3:[(F(2,5),1,F(12,5),1)],4:[(F(-1,5),0,F(9,5),0)],5:[(0,9,1,-1)]}
ok=bad=0
for r in [F(1,200),F(-1,200),F(1,997),F(-3,1001),F(7,3000),F(-1,4999),F(1,7919)]:
    _,Y,fx=run(r,F(-15,2),F(51,10),F(-140),F(60),40000)
    Y={j:L for j,L in Y.items() if L}
    P={j:[(a+s*r,b+t*r) for a,s,b,t in L] for j,L in Z.items()}
    if fx and Y==P: ok+=1
    else: bad+=1; print("MISMATCH",r)
print("RESULT zero samples ok",ok,"mismatch",bad,flush=True)
