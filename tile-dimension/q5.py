# Exact arithmetic in the field Q(sqrt 5): numbers a + b*sqrt(5) with a, b rational (fractions.Fraction).
# Order is decided exactly (compare a^2 with 5 b^2), so no floating point is used anywhere.
from fractions import Fraction as F

def _coerce(o):
    if isinstance(o, Q5): return o
    return Q5(F(o), F(0))

class Q5:
    __slots__ = ("a", "b")
    def __init__(self, a, b=0):
        self.a = F(a); self.b = F(b)
    def __add__(self, o): o = _coerce(o); return Q5(self.a + o.a, self.b + o.b)
    __radd__ = __add__
    def __neg__(self): return Q5(-self.a, -self.b)
    def __sub__(self, o): o = _coerce(o); return Q5(self.a - o.a, self.b - o.b)
    def __rsub__(self, o): o = _coerce(o); return Q5(o.a - self.a, o.b - self.b)
    def __mul__(self, o):
        o = _coerce(o); return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__
    def inv(self):
        n = self.a * self.a - 5 * self.b * self.b      # nonzero unless self == 0 (sqrt 5 is irrational)
        return Q5(self.a / n, -self.b / n)
    def __truediv__(self, o): return self * _coerce(o).inv()
    def __rtruediv__(self, o): return _coerce(o) * self.inv()
    def sign(self):
        a, b = self.a, self.b
        sa = (a > 0) - (a < 0); sb = (b > 0) - (b < 0)
        if sb == 0: return sa
        if sa == 0: return sb
        if sa == sb: return sa
        d = a * a - 5 * b * b                           # |a| vs |b| sqrt5
        return sa if d > 0 else sb
    def __eq__(self, o):
        try: o = _coerce(o)
        except Exception: return NotImplemented
        return self.a == o.a and self.b == o.b
    def __ne__(self, o): return not self.__eq__(o)
    def __hash__(self): return hash(self.a) if self.b == 0 else hash((self.a, self.b))
    def __lt__(self, o): return (self - o).sign() < 0
    def __le__(self, o): return (self - o).sign() <= 0
    def __gt__(self, o): return (self - o).sign() > 0
    def __ge__(self, o): return (self - o).sign() >= 0
    def __float__(self): return float(self.a) + float(self.b) * 5 ** 0.5
    def __repr__(self): return f"({self.a}+{self.b}r5)"

SQRT5 = Q5(0, 1)
if __name__ == "__main__":
    import random
    random.seed(1)
    for _ in range(20000):
        p = Q5(F(random.randint(-50, 50), random.randint(1, 30)), F(random.randint(-50, 50), random.randint(1, 30)))
        q = Q5(F(random.randint(-50, 50), random.randint(1, 30)), F(random.randint(-50, 50), random.randint(1, 30)))
        fp, fq = float(p), float(q)
        if abs(fp - fq) > 1e-9:
            assert (p < q) == (fp < fq)
        assert abs(float(p * q) - fp * fq) < 1e-6 and abs(float(p + q) - fp - fq) < 1e-9
        if q != 0: assert (p / q) * q == p
    print("q5 self-test OK (20000 random pairs)")
