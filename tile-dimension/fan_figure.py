# TikZ data for the fan figure (gamma = 1/2, x = 4/5): the slice of K on the line w = 3/10 + t (line 1 of the fibre
# r = 1/10 + t), heights 0.6 <= u <= 1.3, for 0 < t <= 1/200.
# (1) Grey wedges: the comb law of the fan theorem, u in K iff floor(((u - 0.6)/t - 2)/10) is even, i.e. K-wedges between
#     the rays of slopes 2 + 20k and 12 + 20k through (0.3, 0.6). Drawn only for 0.65 <= u <= 1.25 (where it is proved),
#     and only while a wedge reaches at least 0.2 cm from the axis (the infinitely many thinner ones near t = 0 are left out).
# (2) Black vertical segments: exact slices K cap {w = 3/10 + t} at a few irrational t = c*sqrt(2) (default c = 1,2,3 /1000, all with t <= 1/200), computed in Q(sqrt 2)
#     by iterating the closed branches from the box B = [-15/2, 51/10] x [-140, 60] to an exact fixed point (slice.py);
#     the script checks that on 0.65 <= u <= 1.25 they agree exactly with the comb law.
# Output: TikZ commands on stdout (x-scale: t * XS cm, y-scale: (u - 0.6) * YS cm). Run: python3 fan_figure.py > fan.tikz
# (optional arguments: the values c, e.g. 1/1000 2/1000 3/1000, the default; each fibre takes several minutes)
import sys
from fractions import Fraction as F
from qsqrt import Q
from slice import run
XS = 1200     # cm per unit of t (t in [0, 1/200] -> [0, 6] cm)
YS = F(60, 7) # cm per unit of u (u in [0.6, 1.3] -> [0, 6] cm)
tmax = F(1, 200); lo = F(13, 20); hi = F(5, 4)
def X(t): return float(t * XS)
def Y(u): return float((u - F(3, 5)) * YS)
out = []
# wedges: between u = 0.6 + s1 t and u = 0.6 + s2 t (s1 = 2 + 20k, s2 = 12 + 20k), clipped to lo <= u <= hi, 0 < t <= tmax.
k = 0
while True:
    s1, s2 = 2 + 20 * k, 12 + 20 * k
    # polygon of points (t,u) with s1 t <= u - 0.6 <= s2 t, lo <= u <= hi, t <= tmax
    a, b = lo - F(3, 5), hi - F(3, 5)  # heights y in [a, b]
    # The wedges accumulate at t = 0; stop once a whole wedge lies within 0.2 cm of the axis (the thinner ones are not drawn).
    if X(b / s1) < 0.2: break
    # convex quadrilateral (t, y) of the wedge for a <= y <= b, clipped to t <= tmax (Sutherland-Hodgman, exact)
    quad = [(a / s2, a), (a / s1, a), (b / s1, b), (b / s2, b)]
    pts = []
    for i in range(4):
        P, R = quad[i], quad[(i + 1) % 4]
        inP, inR = P[0] <= tmax, R[0] <= tmax
        if inP: pts.append(P)
        if inP != inR:
            lam = (tmax - P[0]) / (R[0] - P[0]); pts.append((tmax, P[1] + lam * (R[1] - P[1])))
    poly = " -- ".join(f"({X(t):.4f},{Y(y + F(3,5)):.4f})" for t, y in pts)
    out.append(f"\\fill[black!18] {poly} -- cycle;")
    k += 1
# exact slices
cs = [F(a) for a in sys.argv[1:]] if len(sys.argv) > 1 else [F(1, 1000), F(2, 1000), F(3, 1000)]
bad = 0
for c in cs:
    t = Q(0, c); r = Q(F(1, 10), c)
    fc = {}
    Xs, n, delta = run(F(4, 5), F(1, 2), r, W=F(15, 2), U=140, T=40000, verbose=False, fixcheck=fc)
    assert fc.get('fixed_at') is not None
    L = Xs.get(1, [])
    tf = float(t)
    for I in L:
        a, b = I[0], I[2]
        if b < Q(F(3, 5)) or a > Q(F(13, 10)): continue
        af = max(float(a), 0.6); bf = min(float(b), 1.3)
        out.append(f"\\draw[line width=0.9pt] ({tf*XS:.4f},{(af-0.6)*float(YS):.4f}) -- ({tf*XS:.4f},{(bf-0.6)*float(YS):.4f});")
    # compare with the comb law on [lo, hi]
    pred = []; kk = 0
    while True:
        A = Q(F(3, 5)) + t * (2 + 20 * kk); B = A + t * 10
        if A > Q(hi): break
        A2 = A if A > Q(lo) else Q(lo); B2 = B if B < Q(hi) else Q(hi)
        if A2 < B2: pred.append((A2, B2))
        kk += 1
    act = []
    for I in L:
        A2 = I[0] if I[0] > Q(lo) else Q(lo); B2 = I[2] if I[2] < Q(hi) else Q(hi)
        if A2 < B2: act.append((A2, B2))
    ok = act == pred
    bad += (not ok)
    print(f"% t = {c}*sqrt2 = {tf:.6f}: fixed after {fc['fixed_at']} steps, {len(act)} intervals in [0.65,1.25], comb law {'agrees' if ok else 'DISAGREES'}", file=sys.stderr)
print("\n".join(out))
print(f"% exact slices disagreeing with the comb law: {bad}", file=sys.stderr)
