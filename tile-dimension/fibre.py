# Exact fibre computation for the second-order map at rational x.
# State (w,u), threshold s = w + G*u + x, q = +1 if s >= 0 else -1, (w,u) -> (w + x - q, u + w + x - q).
# Fibre over r: the vertical lines w = r + j*delta, delta = generator of the group Z(x+1) + 2Z.
# A set on the fibre = dict j -> sorted list of closed intervals [a,b] (exact numbers: Fraction or Q5).
# Mbar = both closed branches (points on the threshold are sent both ways).
from fractions import Fraction as F
from math import gcd

def delta_of(x):
    # x+1 = P/Q, 2 = 2Q/Q ; group generated = gcd(P, 2Q)/Q
    y = F(x) + 1
    return F(gcd(y.numerator, 2 * y.denominator), y.denominator)

class Fibre:
    def __init__(self, x, G, r):
        self.x = F(x); self.G = F(G); self.r = r; self.d = delta_of(x)
        self.jp = (self.x - 1) / self.d; self.jm = (self.x + 1) / self.d
        assert self.jp.denominator == 1 and self.jm.denominator == 1
        self.jp = int(self.jp); self.jm = int(self.jm)
    def w(self, j): return self.r + j * self.d
    def thr(self, j):  # u at which s = 0 on line j
        return -(self.w(j) + self.x) / self.G
    def image(self, S):
        out = {}
        for j, ivs in S.items():
            t = self.thr(j)
            for a, b in ivs:
                if b >= t:   # plus part [max(a,t), b]
                    lo = a if a > t else t; j2 = j + self.jp; sh = self.w(j2)
                    out.setdefault(j2, []).append((lo + sh, b + sh))
                if a <= t:   # minus part [a, min(b,t)]
                    hi = b if b < t else t; j2 = j + self.jm; sh = self.w(j2)
                    out.setdefault(j2, []).append((a + sh, hi + sh))
        return merge(out)

def merge(d):
    out = {}
    for j, iv in d.items():
        iv = sorted(iv, key=lambda p: (p[0], p[1]))
        cur = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= cur[-1][1]:
                if b > cur[-1][1]: cur[-1][1] = b
            else: cur.append([a, b])
        out[j] = [tuple(c) for c in cur]
    return out

def length(S):
    return sum((b - a for ivs in S.values() for a, b in ivs), 0)

def same(S, T):
    return {j: v for j, v in S.items() if v} == {j: v for j, v in T.items() if v}

def attractor(fb, S0, kmax=100000):
    """Iterate Mbar from S0 until Mbar(S) == S exactly. Returns (k, S) or (None, S)."""
    S = merge(S0)
    for k in range(kmax):
        T = fb.image(S)
        if same(T, S): return k, S
        S = T
    return None, S

def box_slice(fb, W, U):
    """Slice of the box |w| <= W, |u| <= U on the fibre."""
    S = {}
    jlo = int((-W - fb.r) / fb.d) - 1 if not hasattr(fb.r, 'a') else int((-W - float(fb.r)) / fb.d) - 1
    for j in range(jlo, jlo + int(2 * W / fb.d) + 4):
        w = fb.w(j)
        if -W <= w <= W: S[j] = [(F(-U) + 0 * w, F(U) + 0 * w)]
    return S
