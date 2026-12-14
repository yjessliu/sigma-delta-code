# Test of steps (a),(b),(d): at random irrational r0 in Q(sqrt5) compute the fibre attractor J exactly,
# with exact r-slopes of all endpoints (dual numbers). Then at r1 = r0 + h (h tiny, irrational) recompute directly
# and compare with the affine prediction. Also check length = m * (total circle length) with m integer.
import sys, random
from fractions import Fraction as F
from q5 import Q5
from fibre import *
from dual import Du
def att(x, G, r, dual):
    fb = Fibre(x, G, Du(r, 1) if dual else r); d = fb.d
    z = (lambda v: Du(Q5(v), 0)) if dual else (lambda v: Q5(v))
    S0 = {j: [(z(-12), z(12))] for j in range(int(-6 / d) - 2, int(6 / d) + 2)}
    k, S = attractor(fb, S0, 100000)
    return k, S, d
if __name__ == "__main__":
    random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    cases = [(F(4,5), F(1,2)), (F(0), F(1)), (F(1,7), F(1)), (F(1,4), F(1)), (F(2,3), F(1)), (F(-1,2), F(1)), (F(0), F(1,2)), (F(1,5), F(1,2))]
    bad = 0; tot = 0; worst = 0
    for (x, G) in cases:
        for trial in range(6):
            d = delta_of(x)
            r0 = Q5(F(random.randint(0, 999), 1000) * d, F(random.randint(1, 99), 100000))
            k, S, _ = att(x, G, r0, True)
            L = length(S); m = L.v / (4 / d)
            for e in (F(1, 10**6), F(-1, 10**7)):
                h = Q5(0, e)
                k1, S1, _ = att(x, G, r0 + h, False)
                pred = {j: [(a.v + a.s * h, b.v + b.s * h) for a, b in iv] for j, iv in S.items()}
                tot += 1
                ok = same(pred, S1)
                nint = sum(len(v) for v in S.values()); worst = max(worst, nint)
                if not ok: bad += 1; print("MISMATCH", x, G, float(r0), e, nint)
            assert m.b == 0 and m.a.denominator == 1, m
        print(f"x={x} G={G}: done, m values ok", flush=True)
    print(f"persistence tests: {tot}, mismatches {bad}, max #intervals {worst}")
