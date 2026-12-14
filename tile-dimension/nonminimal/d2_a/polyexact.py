# Exact convex-polygon tools over Q(sqrt5) (points are tuples of Q5).
from qsqrt5 import *
def area(P):
    s = Q5(0)
    for k in range(len(P)):
        (x1, y1), (x2, y2) = P[k], P[(k + 1) % len(P)]
        s = s + x1 * y2 - x2 * y1
    return s / 2
def absarea(P):
    a = area(P) if len(P) >= 3 else Q5(0)
    return a if a.sign() >= 0 else -a
def clip(P, n, c):
    """keep {v : n.v <= c} (closure; areas only)."""
    out = []
    m = len(P)
    for k in range(m):
        A, B = P[k], P[(k + 1) % m]
        fa = n[0] * A[0] + n[1] * A[1] - c; fb = n[0] * B[0] + n[1] * B[1] - c
        if fa.sign() <= 0: out.append(A)
        if fa.sign() * fb.sign() < 0:
            t = fa / (fa - fb)
            out.append((A[0] + t * (B[0] - A[0]), A[1] + t * (B[1] - A[1])))
    return out
def ccw(P):
    return P if area(P).sign() >= 0 else P[::-1]
def inter(P, Q):
    """intersection of convex polygons P, Q."""
    Q = ccw(Q); R = list(P)
    for k in range(len(Q)):
        if len(R) < 3: return []
        A, B = Q[k], Q[(k + 1) % len(Q)]
        # inside of CCW edge AB: cross(B-A, v-A) >= 0  <=>  n.v <= c with n = (dy, -dx)
        n = (B[1] - A[1], A[0] - B[0]); c = n[0] * A[0] + n[1] * A[1]
        R = clip(R, n, c)
    return R if len(R) >= 3 else []
def affine(P, L, t):
    return [(L[0][0] * x + L[0][1] * y + t[0], L[1][0] * x + L[1][1] * y + t[1]) for (x, y) in P]
