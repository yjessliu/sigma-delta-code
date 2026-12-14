# Exact arithmetic in Q(sqrt D), D a squarefree positive integer (set qd.D before use via set_D).
from fractions import Fraction as F
D = 5
def set_D(d):
    global D; D = d
class QD:
    __slots__ = ("a", "b")
    def __init__(s, a=0, b=0): s.a = F(a); s.b = F(b)
    @staticmethod
    def c(x): return x if isinstance(x, QD) else QD(x)
    def __add__(s, o): o = QD.c(o); return QD(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return QD(-s.a, -s.b)
    def __sub__(s, o): return s + (-QD.c(o))
    def __rsub__(s, o): return QD.c(o) - s
    def __mul__(s, o): o = QD.c(o); return QD(s.a * o.a + D * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def inv(s):
        n = s.a * s.a - D * s.b * s.b; return QD(s.a / n, -s.b / n)
    def __truediv__(s, o): return s * QD.c(o).inv()
    def __rtruediv__(s, o): return QD.c(o) * s.inv()
    def sign(s):
        a, b = s.a, s.b
        if b == 0: return (a > 0) - (a < 0)
        if a == 0: return (b > 0) - (b < 0)
        if a > 0 and b > 0: return 1
        if a < 0 and b < 0: return -1
        d = a * a - D * b * b
        return ((d > 0) - (d < 0)) * (1 if a > 0 else -1)
    def __lt__(s, o): return (s - o).sign() < 0
    def __le__(s, o): return (s - o).sign() <= 0
    def __gt__(s, o): return (s - o).sign() > 0
    def __ge__(s, o): return (s - o).sign() >= 0
    def __eq__(s, o): o = QD.c(o); return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def __float__(s): return float(s.a) + float(s.b) * D ** .5
    def __repr__(s): return f"({s.a}{'+' if s.b >= 0 else '-'}{abs(s.b)}√{D})"
