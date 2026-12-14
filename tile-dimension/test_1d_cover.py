"""Exact adversarial test of the finite-images theorem in dimension 1.

Map (Guntürk–Thao class, d = 1, L = 1, lattice Z):  T(v) = v + alpha + n_i  for v in [c_i, c_{i+1}),
with alpha irrational (in Q(sqrt2)), rational cut points c_i, integer jumps n_i.  The torus map is the
rotation by alpha (minimal).  We iterate F_{k+1} = T(F_k) from a big interval F_0 with T(F_0) inside F_0,
exactly, until F_{k+1} == F_k.  Then K = closure(F) is admissible (T(F) = F; lemma "which sets are admissible"(a)).  Theorem: every
endpoint of K lies in  Abar^j(cuts inside K)  for some j <= N.  We compute the least such N and check
every endpoint is covered.  Arithmetic: exact in Q(sqrt2).
Run: python3 test_1d_cover.py [trials] [seed] [rational]   (rational = negative control: alpha rational)
"""
import sys, random
from fractions import Fraction as Fr


class Q2:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(s.a + o.a, s.b + o.b)

    def __sub__(s, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(s.a - o.a, s.b - o.b)

    def sign(s):
        a, b = s.a, s.b
        if a >= 0 and b >= 0:
            return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0:
            return -1
        # opposite signs: compare a^2 with 2 b^2
        d = a * a - 2 * b * b
        if a > 0:
            return 1 if d > 0 else -1
        return -1 if d > 0 else 1

    def __lt__(s, o): return (s - o).sign() < 0
    def __le__(s, o): return (s - o).sign() <= 0
    def __eq__(s, o): return (s - o).sign() == 0
    def __hash__(s): return hash((s.a, s.b))
    def __float__(s): return float(s.a) + float(s.b) * 2 ** 0.5
    def __repr__(s): return f"{float(s):.6f}"


RATIONAL = False


def make_map(rng):
    if RATIONAL:
        alpha = Q2(Fr(rng.randint(1, 9), 10))
        r = rng.randint(1, 4)
        cuts = sorted(set(Fr(rng.randint(-30, 30), 10) for _ in range(r)))
        jumps = [0] + [rng.choice([-2, -1, 0, 0, 1]) for _ in range(len(cuts) - 1)] + [rng.choice([-1, -2])]
        return alpha, cuts, jumps
    alpha = Q2(Fr(rng.randint(1, 9), 10), Fr(rng.choice([-1, 1]) * rng.randint(1, 5), 10))
    # keep alpha in (0,1)
    while not (Q2(0) < alpha and alpha < Q2(1)):
        alpha = Q2(Fr(rng.randint(1, 9), 10), Fr(rng.choice([-1, 1]) * rng.randint(1, 5), 10))
    r = rng.randint(1, 4)
    cuts = sorted(set(Fr(rng.randint(-30, 30), 10) for _ in range(r)))
    # pieces: (-inf,c0),[c0,c1),...,[c_{r-1},inf); jumps: leftmost >= 0 side keeps, rightmost pushes left
    jumps = []
    for i in range(len(cuts) + 1):
        if i == 0:
            jumps.append(rng.choice([0]))
        elif i == len(cuts):
            jumps.append(rng.choice([-1, -2]))
        else:
            jumps.append(rng.choice([-2, -1, 0, 0, 1]))
    return alpha, cuts, jumps


def piece_intervals(cuts, lo, hi):
    pts = [lo] + [Q2(c) for c in cuts if lo < Q2(c) and Q2(c) < hi] + [hi]
    return pts


def image(F, alpha, cuts, jumps):
    """F: list of half-open intervals [a,b). Return T(F) as merged list."""
    out = []
    cq = [Q2(c) for c in cuts]
    for (a, b) in F:
        pts = [a] + [c for c in cq if a < c and c < b] + [b]
        for k in range(len(pts) - 1):
            x0, x1 = pts[k], pts[k + 1]
            # piece index of x0 (half-open [c_i, c_{i+1}))
            i = sum(1 for c in cq if c <= x0)
            sh = alpha + jumps[i]
            out.append((x0 + sh, x1 + sh))
    return merge(out)


def merge(iv):
    iv = sorted(iv, key=lambda t: float(t[0]))
    # float sort then fix exactly
    iv.sort(key=lambda t: (float(t[0])))
    res = []
    for a, b in iv:
        if res and a <= res[-1][1]:
            if res[-1][1] < b:
                res[-1] = (res[-1][0], b)
        else:
            res.append((a, b))
    return res


def closed_branch_images(points, alpha, cuts, jumps):
    """Abar of a finite point set: each point p goes by every branch i with p in closure(Omega_i)."""
    cq = [Q2(c) for c in cuts]
    out = set()
    for p in points:
        for i in range(len(jumps)):
            lo = cq[i - 1] if i > 0 else None
            hi = cq[i] if i < len(cq) else None
            ok = (lo is None or lo <= p) and (hi is None or p <= hi)
            if ok:
                out.add(p + alpha + jumps[i])
    return out


def trial(rng, maxit=400):
    alpha, cuts, jumps = make_map(rng)
    F = [(Q2(-12), Q2(12))]
    F1 = image(F, alpha, cuts, jumps)
    if not (Q2(-12) <= F1[0][0] and F1[-1][1] <= Q2(12)):
        return ("not_absorbing", alpha, cuts, jumps)
    for it in range(maxit):
        G = image(F, alpha, cuts, jumps)
        if len(G) == len(F) and all(g[0] == f[0] and g[1] == f[1] for g, f in zip(G, F)):
            break
        F = G
    else:
        return ("no_stab", alpha, cuts, jumps)
    ends = set()
    for a, b in F:
        ends.add(a); ends.add(b)
    lo, hi = F[0][0], F[-1][1]
    # cut points in K = closure(F)
    seeds = set(Q2(c) for c in cuts if any(a <= Q2(c) and Q2(c) <= b for a, b in F))
    covered, N, cur = set(), 0, set(seeds)
    for j in range(1, 3000):
        cur = closed_branch_images(cur, alpha, cuts, jumps)
        cur = set(p for p in cur if any(a <= p and p <= b for a, b in F))  # stay in K (preimages in K)
        newly = set(e for e in ends if e in cur)
        if newly - covered:
            N = j
        covered |= newly
        if covered == ends:
            break
    ok = covered == ends
    return ("ok" if ok else "UNCOVERED", alpha, cuts, jumps, len(F), len(ends), N, it)


def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    global RATIONAL
    RATIONAL = len(sys.argv) > 3 and sys.argv[3] == "rational"
    rng = random.Random(seed)
    counts, worst = {}, None
    for t in range(trials):
        res = trial(rng)
        counts[res[0]] = counts.get(res[0], 0) + 1
        if res[0] == "UNCOVERED" and counts["UNCOVERED"] <= 3:
            print("UNCOVERED", res[1], [str(c) for c in res[2]], res[3], "intervals", res[4])
        if res[0] == "ok" and (worst is None or res[6] > worst[6] or (res[6] == worst[6] and res[5] > worst[5])):
            worst = res
    print("counts:", counts)
    if worst:
        print("worst ok case: alpha=%s cuts=%s jumps=%s intervals=%d endpoints=%d N=%d iterations=%d" % (
            worst[1], [str(c) for c in worst[2]], worst[3], worst[4], worst[5], worst[6], worst[7]))


if __name__ == "__main__":
    main()
