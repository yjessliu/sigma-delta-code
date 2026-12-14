# Exact arithmetic in Q(sqrt5): numbers a + b*sqrt5 with a, b Fractions.
from fractions import Fraction as F
class Q5:
    __slots__ = ("a", "b")
    def __init__(s, a=0, b=0): s.a = F(a); s.b = F(b)
    @staticmethod
    def c(x): return x if isinstance(x, Q5) else Q5(x)
    def __add__(s, o): o = Q5.c(o); return Q5(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return Q5(-s.a, -s.b)
    def __sub__(s, o): return s + (-Q5.c(o))
    def __rsub__(s, o): return Q5.c(o) - s
    def __mul__(s, o): o = Q5.c(o); return Q5(s.a * o.a + 5 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def inv(s):
        n = s.a * s.a - 5 * s.b * s.b
        if n == 0: raise ZeroDivisionError
        return Q5(s.a / n, -s.b / n)
    def __truediv__(s, o): return s * Q5.c(o).inv()
    def __rtruediv__(s, o): return Q5.c(o) * s.inv()
    def sign(s):
        # exact sign of a + b sqrt5
        a, b = s.a, s.b
        if b == 0: return (a > 0) - (a < 0)
        if a == 0: return (b > 0) - (b < 0)
        if a > 0 and b > 0: return 1
        if a < 0 and b < 0: return -1
        d = a * a - 5 * b * b  # sign of |a| - |b| sqrt5
        if a > 0: return (d > 0) - (d < 0)
        return -((d > 0) - (d < 0))
    def __lt__(s, o): return (s - o).sign() < 0
    def __le__(s, o): return (s - o).sign() <= 0
    def __gt__(s, o): return (s - o).sign() > 0
    def __ge__(s, o): return (s - o).sign() >= 0
    def __eq__(s, o): o = Q5.c(o); return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def __float__(s): return float(s.a) + float(s.b) * 5 ** .5
    def __repr__(s): return f"({s.a}{'+' if s.b >= 0 else '-'}{abs(s.b)}√5)"
SQ5 = Q5(0, 1); PHI = Q5(F(1, 2), F(1, 2)); IPHI = PHI - 1
