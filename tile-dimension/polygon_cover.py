# Exact test of the boundary lemma:  boundary(K) is contained in  U_{j=1..N}  Mbar^j(D ∩ K),
# where K is a polygonal invariant set found by iterating a parallelogram until the area is exactly 4,
# D is the threshold line w + GAMMA*u + x = 0, and Mbar applies both closed branches of the map.
# Numbers: fractions.Fraction (rational x) or q5.Q5 (x in Q(sqrt5)). No floating point in any test.
# usage: python3 polygon_cover.py GAMMA R Kmax x1 x2 ...   with x like 1/5 or "a,b" meaning a + b*sqrt5 (a, b rational)
import sys, time
from fractions import Fraction as F
import geom
from q5 import Q5

def parse(s):
    if "," in s:
        a, b = s.split(","); return Q5(F(a), F(b))
    return F(s)

def D_cap_K(pieces, x, g):
    """Segments of the line D: w + g*u + x = 0 inside the convex pieces, as (m, c, w1, w2) with u = m*w + c."""
    m = -1 / g; c = -x / g
    out = []
    for P in pieces:
        lo = None; hi = None
        for (a, b, cc) in geom.halfplanes(P):
            # a*w + b*(m*w + c) + cc >= 0
            k = a + b * m; r = b * c + cc
            if k == 0:
                if r < 0: lo = 1; hi = 0; break
                continue
            t = -r / k
            if k > 0: lo = t if lo is None or t > lo else lo
            else:     hi = t if hi is None or t < hi else hi
        if lo is not None and hi is not None and lo < hi:
            out.append((m, c, lo, hi))
    return out

def step_segments(segs, x, g):
    """Both closed branches applied to segments (m, c, w1, w2)."""
    res = []
    for (m, c, w1, w2) in segs:
        k = 1 + g * m; r = g * c + x           # sign of w + g*u + x along the segment: k*w + r
        parts = []                              # (w1, w2, branch)
        if k == 0:
            if r >= 0: parts.append((w1, w2, +1))
            if r <= 0: parts.append((w1, w2, -1))
        else:
            t = -r / k
            # plus side: k*w + r >= 0
            if k > 0:
                if w2 > t: parts.append((max(w1, t), w2, +1))
                if w1 < t: parts.append((w1, min(w2, t), -1))
            else:
                if w1 < t: parts.append((w1, min(w2, t), +1))
                if w2 > t: parts.append((max(w1, t), w2, -1))
        for (a, b, q) in parts:
            # (w,u) -> (w + x - q, u + w + x - q): new line u' = (m+1) w' + c - m (x - q)
            res.append((m + 1, c - m * (x - q), a + x - q, b + x - q))
    return res

def merge(d):
    """d: dict line -> list of intervals; returns dict line -> sorted disjoint merged intervals."""
    out = {}
    for key, iv in d.items():
        iv = sorted(iv, key=lambda t: geom._Key(t[0]))
        cur = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= cur[-1][1]:
                if b > cur[-1][1]: cur[-1][1] = b
            else: cur.append([a, b])
        out[key] = cur
    return out

def covered(edge, cov):
    m, c, w1, w2 = edge
    for a, b in cov.get((m, c), []):
        if a <= w1 and w2 <= b: return True
    return False

def run_one(x, g, R, Kmax, jmax=400):
    geom.GAMMA = g
    t0 = time.time()
    k, segs, S, a = geom.run(x, R, Kmax)
    if k is None:
        return f"x={x}: no stabilisation within {Kmax} steps (area - 4 = {float(a - 4):.3e}, {len(segs)} edges)"
    MS = geom.image_disjoint(S, x)
    inv = geom.subtract_set(MS, S) == [] and geom.total_area2(MS) / 2 == 4
    edges = [(s[0], s[1], s[2], s[3]) for s in segs]
    slopes = sorted(set(e[0] for e in edges), key=geom._Key)
    cur = D_cap_K(S, x, g)
    cov = {}; N = None; first = {}
    for j in range(1, jmax + 1):
        cur = step_segments(cur, x, g)
        d = {key: [tuple(t) for t in v] for key, v in cov.items()}
        for (m, c, w1, w2) in cur: d.setdefault((m, c), []).append((w1, w2))
        cov = merge(d)
        cur = [(m, c, a_, b_) for (m, c), iv in merge(_group(cur)).items() for (a_, b_) in iv]
        for e in edges:
            if e not in first and covered(e, cov): first[e] = j
        if len(first) == len(edges): N = j; break
    return (f"x={x} (~{float(x):.5f}) gamma={g}: K = M^{k}(P_{R}), area exactly 4, invariant={inv}, {len(edges)} boundary edges, "
            f"slopes {[str(s) for s in slopes]}; boundary covered by images of D∩K up to j = N = {N}"
            f"{'' if N else ' NOT COVERED within ' + str(jmax)}; t={time.time() - t0:.1f}s")

def _group(cur):
    d = {}
    for (m, c, w1, w2) in cur: d.setdefault((m, c), []).append((w1, w2))
    return d

if __name__ == "__main__":
    g = F(sys.argv[1]); R = int(sys.argv[2]); Kmax = int(sys.argv[3])
    for s in sys.argv[4:]:
        print(run_one(parse(s), g, R, Kmax), flush=True)
