from fractions import Fraction as F
class Q:
    """a + b*sqrt(D) exact"""
    D = 2
    __slots__=('a','b')
    def __init__(s,a,b=0): s.a=F(a); s.b=F(b)
    def __add__(s,o):
        o=o if isinstance(o,Q) else Q(o); return Q(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return Q(-s.a,-s.b)
    def __sub__(s,o): return s+(-(o if isinstance(o,Q) else Q(o)))
    def __rsub__(s,o): return Q(o)-s
    def __mul__(s,o):
        if isinstance(o,Q): return Q(s.a*o.a+s.b*o.b*Q.D, s.a*o.b+s.b*o.a)
        return Q(s.a*o,s.b*o)
    __rmul__=__mul__
    def sign(s):
        a,b=s.a,s.b
        if b==0: return (a>0)-(a<0)
        if a==0: return (b>0)-(b<0)
        if a>0 and b>0: return 1
        if a<0 and b<0: return -1
        # opposite signs
        v=a*a-b*b*Q.D
        return (1 if a>0 else -1) if v>0 else (1 if b>0 else -1)
    def __lt__(s,o): return (s-o).sign()<0
    def __le__(s,o): return (s-o).sign()<=0
    def __gt__(s,o): return (s-o).sign()>0
    def __ge__(s,o): return (s-o).sign()>=0
    def __eq__(s,o): return (s-o).sign()==0
    def __hash__(s): return hash((s.a,s.b))
    def __float__(s): return float(s.a)+float(s.b)*Q.D**0.5
    def __repr__(s): return f"({s.a}{'+' if s.b>=0 else ''}{s.b}r{Q.D})"
