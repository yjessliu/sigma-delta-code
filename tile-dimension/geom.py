# Exact geometry kernel for the second-order map M(w,u) = (w+x-q, u+w+x-q), q = sign(w + GAMMA*u + x).
# (GAMMA = 1 is the greedy rule.) Numbers: fractions.Fraction or q5.Q5.
# Sets are finite unions of convex polygons (lists of ccw vertices) with pairwise disjoint interiors.
# Every edge has an x-independent direction: slope an integer, or vertical (internal cuts only).
# All divisions are by constants or exact, so every vertex is affine in x.
from fractions import Fraction as F
from collections import defaultdict

def area2(P):
    s = 0
    n = len(P)
    for i in range(n):
        x1, y1 = P[i]; x2, y2 = P[(i + 1) % n]
        s = s + x1 * y2 - x2 * y1
    return s  # twice the area (ccw positive)

def _dedup(out):
    res = []
    for p in out:
        if not res or p != res[-1]:
            res.append(p)
    if len(res) > 1 and res[0] == res[-1]:
        res.pop()
    if len(res) < 3 or area2(res) == 0:
        return []
    return res

def clip(P, a, b, c):
    """Part of convex P with a*w + b*u + c >= 0; a, b are constants, c may depend on x."""
    n = len(P)
    if n == 0:
        return []
    vals = [a * p[0] + b * p[1] + c for p in P]
    sg = [(v > 0) - (v < 0) for v in vals]
    out = []
    for i in range(n):
        p, q = P[i], P[(i + 1) % n]
        if sg[i] >= 0:
            out.append(p)
        if sg[i] * sg[(i + 1) % n] < 0:
            dw = q[0] - p[0]
            if dw == 0:                       # vertical edge: w = p.w
                w = p[0]; u = (-(c + a * w)) / b
            else:
                m = (q[1] - p[1]) / dw         # exact: a constant
                k = p[1] - m * p[0]            # edge line u = m*w + k
                w = (-(c + b * k)) / (a + b * m); u = m * w + k
            out.append((w, u))
    return _dedup(out)

def halfplanes(Q):
    """(a,b,c) with a,b constant and a*w+b*u+c >= 0 on the ccw convex polygon Q, one per edge."""
    hs = []
    n = len(Q)
    for i in range(n):
        (x1, y1), (x2, y2) = Q[i], Q[(i + 1) % n]
        dw = x2 - x1
        if dw == 0:
            a = F(-1) if y2 > y1 else F(1); b = F(0)
        else:
            m = (y2 - y1) / dw
            m = m.c[0] if hasattr(m, "c") else m
            if dw > 0: a, b = -m, F(1)
            else:      a, b = m, F(-1)
        hs.append((a, b, -(a * x1 + b * y1)))
    return hs

def subtract(P, hsQ):
    out = []; rest = P
    for (a, b, c) in hsQ:
        if not rest: break
        o = clip(rest, -a, -b, -c)
        if o: out.append(o)
        rest = clip(rest, a, b, c)
    return out

def intersect(P, hsQ):
    rest = P
    for (a, b, c) in hsQ:
        if not rest: break
        rest = clip(rest, a, b, c)
    return rest

def bbox(P):
    xs = [p[0] for p in P]; ys = [p[1] for p in P]
    return min(xs), max(xs), min(ys), max(ys)

def bb_disjoint(b1, b2):
    return b1[1] <= b2[0] or b2[1] <= b1[0] or b1[3] <= b2[2] or b2[3] <= b1[2]

def subtract_set(Ps, Qs):
    Qd = [(halfplanes(Q), bbox(Q)) for Q in Qs]
    out = []
    for P in Ps:
        cur = [P]
        for hs, bq in Qd:
            nxt = []
            for R in cur:
                if bb_disjoint(bbox(R), bq): nxt.append(R)
                else: nxt.extend(subtract(R, hs))
            cur = nxt
            if not cur: break
        out.extend(cur)
    return out

def intersect_set(Ps, Qs):
    Qd = [(halfplanes(Q), bbox(Q)) for Q in Qs]
    out = []
    for P in Ps:
        bp = bbox(P)
        for hs, bq in Qd:
            if not bb_disjoint(bp, bq):
                r = intersect(P, hs)
                if r: out.append(r)
    return out

def total_area2(Ps):
    s = F(0)
    for P in Ps:
        s = s + area2(P)
    return s

GAMMA = F(1)
def step_set(Ps, x):
    """M_x(w,u) = (w + x - q, u + w + x - q), q = +1 if w + u + x >= 0, else -1."""
    A = []; B = []
    for P in Ps:
        plus = clip(P, F(1), GAMMA, x); minus = clip(P, F(-1), -GAMMA, -x)
        if plus:  A.append([(w + x - 1, u + w + x - 1) for (w, u) in plus])
        if minus: B.append([(w + x + 1, u + w + x + 1) for (w, u) in minus])
    return A, B

def image_disjoint(Ps, x):
    A, B = step_set(Ps, x)
    return A + subtract_set(B, A)

# ---------- canonical boundary and re-decomposition ----------
def boundary_edges(Ps):
    """Boundary of the union as segments (m, c, w1, w2, sign) on lines u = m*w + c; sign +1: interior above."""
    lines = defaultdict(list); vert = defaultdict(list)
    for P in Ps:
        n = len(P)
        for i in range(n):
            (x1, y1), (x2, y2) = P[i], P[(i + 1) % n]
            if x1 == x2:
                if y1 < y2: vert[x1].append((y1, +1)); vert[x1].append((y2, -1))
                else:       vert[x1].append((y2, -1)); vert[x1].append((y1, +1))
                continue
            m = (y2 - y1) / (x2 - x1)
            m = m.c[0] if hasattr(m, "c") else m
            c = y1 - m * x1
            if x1 < x2: lines[(m, c)].append((x1, +1)); lines[(m, c)].append((x2, -1))
            else:       lines[(m, c)].append((x2, -1)); lines[(m, c)].append((x1, +1))
    for w0, ev in vert.items():
        d = defaultdict(int)
        for yy, sg in ev: d[yy] += sg
        cur = 0
        for yy in sorted(d):
            cur += d[yy]
            if cur != 0: raise ValueError("vertical boundary edge survives")
    out = []
    for (m, c), ev in lines.items():
        d = defaultdict(int)
        for xx, s in ev: d[xx] += s
        cur = 0; start = None
        for xx in sorted(d):
            new = cur + d[xx]
            if new != cur:
                if cur != 0:
                    if abs(cur) > 1: raise ValueError("overlapping interiors")
                    out.append((m, c, start, xx, 1 if cur > 0 else -1))
                start = xx
            cur = new
        if cur != 0: raise ValueError("unbalanced")
    return out

def trapezoids(segs):
    ws = sorted(set([s[2] for s in segs] + [s[3] for s in segs]))
    active = {}; res = []
    def emit(lo, up, a, b):
        Q = _dedup([(a, lo[0] * a + lo[1]), (b, lo[0] * b + lo[1]), (b, up[0] * b + up[1]), (a, up[0] * a + up[1])])
        if Q: res.append(Q)
    for i in range(len(ws) - 1):
        a, b = ws[i], ws[i + 1]
        mid = (a + b) / 2
        cross = [s for s in segs if s[2] <= a and s[3] >= b]
        vals = [s[0] * mid + s[1] for s in cross]
        order = sorted(range(len(cross)), key=lambda j: _Key(vals[j]))
        cross = [cross[j] for j in order]
        if len(cross) % 2: raise ValueError("odd crossing")
        for j in range(len(cross) - 1):      # no two boundary segments cross inside the slab
            s1, s2 = cross[j], cross[j + 1]
            if not (s1[0] * a + s1[1] <= s2[0] * a + s2[1] and s1[0] * b + s1[1] <= s2[0] * b + s2[1]):
                raise ValueError("boundary segments cross")
        pairs = set()
        for j in range(0, len(cross), 2):
            lo, up = cross[j], cross[j + 1]
            if not (lo[4] == 1 and up[4] == -1): raise ValueError("bad pairing")
            pairs.add((lo, up))
        for key in list(active):
            if key not in pairs: emit(key[0], key[1], active.pop(key), a)
        for key in pairs:
            if key not in active: active[key] = a
    for key in list(active):
        emit(key[0], key[1], active.pop(key), ws[-1])
    return res

class _Key:
    __slots__ = ("v",)
    def __init__(self, v): self.v = v
    def __lt__(self, o): return self.v < o.v

def canon(Ps):
    segs = boundary_edges(Ps)
    return segs, trapezoids(segs)

def P_R(R):
    """Parallelogram |u| <= R, |u - w| <= R: R^2 lattice tiles, area 4R^2."""
    return [(F(-2 * R), F(-R)), (F(0), F(-R)), (F(2 * R), F(R)), (F(0), F(R))]

def run(x, R, K, stop_area=None, verbose=False):
    """Iterate P_R under M_x up to K times. Stop when the area is identically 4 (or when stop_area is given
    and stop_area(area) is True). Returns (k or None, boundary segments, pieces, area)."""
    S = [P_R(R)]
    for k in range(1, K + 1):
        S = image_disjoint(S, x)
        segs, S = canon(S)
        a = total_area2(S) / 2
        if verbose: print(k, len(S), len(segs), float(a), flush=True)
        if a == 4 or (stop_area is not None and stop_area(a)):
            return k, segs, S, a
    return None, segs, S, a
