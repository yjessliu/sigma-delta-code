# Numbers carried with their derivative in r: value (exact, Q5 or Fraction) and slope (Fraction).
# All operations of the fibre map are additions of r-affine quantities, so slope is exact.
# Order is decided by value only (the point r0 itself).
from fractions import Fraction as F
class Du:
    __slots__ = ("v", "s")
    def __init__(self, v, s=F(0)): self.v = v; self.s = F(s)
    def __add__(self, o):
        if isinstance(o, Du): return Du(self.v + o.v, self.s + o.s)
        return Du(self.v + o, self.s)
    __radd__ = __add__
    def __neg__(self): return Du(-self.v, -self.s)
    def __sub__(self, o): return self + (-o if isinstance(o, Du) else -o)
    def __rsub__(self, o): return (-self) + o
    def __mul__(self, o):
        assert not isinstance(o, Du); return Du(self.v * o, self.s * F(o))
    __rmul__ = __mul__
    def __truediv__(self, o):
        assert not isinstance(o, Du); return Du(self.v / o, self.s / F(o))
    def _v(o): return o.v if isinstance(o, Du) else o
    def __lt__(self, o): return self.v < Du._v(o)
    def __le__(self, o): return self.v <= Du._v(o)
    def __gt__(self, o): return self.v > Du._v(o)
    def __ge__(self, o): return self.v >= Du._v(o)
    def __eq__(self, o): return self.v == Du._v(o)
    def __hash__(self): return hash(self.v)
    def __repr__(self): return f"[{float(self.v):.6f} slope {self.s}]"
