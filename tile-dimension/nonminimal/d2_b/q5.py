# exact arithmetic in Q(sqrt5): x = a + b*sqrt5, a,b Fractions
from fractions import Fraction as Fr
class Q5:
    __slots__=('a','b')
    def __init__(s,a=0,b=0): s.a=Fr(a); s.b=Fr(b)
    def __add__(s,o): o=q(o); return Q5(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return Q5(-s.a,-s.b)
    def __sub__(s,o): o=q(o); return Q5(s.a-o.a,s.b-o.b)
    def __rsub__(s,o): return q(o)-s
    def __mul__(s,o): o=q(o); return Q5(s.a*o.a+5*s.b*o.b, s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def inv(s):
        n=s.a*s.a-5*s.b*s.b; assert n!=0; return Q5(s.a/n,-s.b/n)
    def __truediv__(s,o): return s*q(o).inv()
    def __rtruediv__(s,o): return q(o)*s.inv()
    def sign(s):
        a,b=s.a,s.b
        if b==0: return (a>0)-(a<0)
        if a==0: return (b>0)-(b<0)
        if a>0 and b>0: return 1
        if a<0 and b<0: return -1
        # opposite signs: compare a^2 vs 5b^2
        d=a*a-5*b*b
        return (1 if a>0 else -1) if d>0 else (1 if b>0 else -1)
    def __lt__(s,o): return (s-o).sign()<0
    def __le__(s,o): return (s-o).sign()<=0
    def __gt__(s,o): return (s-o).sign()>0
    def __ge__(s,o): return (s-o).sign()>=0
    def __eq__(s,o): o=q(o); return s.a==o.a and s.b==o.b
    def __hash__(s): return hash((s.a,s.b))
    def __float__(s): return float(s.a)+float(s.b)*5**0.5
    def __repr__(s): return f"({s.a}+{s.b}r5)"
def q(x): return x if isinstance(x,Q5) else Q5(x,0)
R5=Q5(0,1); PHI=Q5(Fr(1,2),Fr(1,2)); IPHI=PHI-1; H=IPHI*IPHI  # h=phi^-2
