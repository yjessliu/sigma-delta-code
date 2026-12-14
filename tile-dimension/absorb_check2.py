# Test of Steps 4-5 of the absorption lemma (Appendix A), exact Fractions, counting ENTRIES not steps.
# Asserts: (i) while an amplitude a > A*, the next amplitude is < max(A*, a - K/2);
#          (ii) once an amplitude is <= A*, all later ones are <= A*;
#          (iii) amplitude <= A* after at most 2*a0/K + 1 entries (a0 = first amplitude, or A* if smaller).
import sys, random
from fractions import Fraction as F
random.seed(11)
cases = [(F(1,2), x) for x in (F(4,5), F(0), F(9,10), F(-99,100), F(99,100))] + \
        [(F(1), F(1,8)), (F(1), F(-97,100)), (F(19,10), F(1,3)), (F(199,100), F(0)), (F(1,10), F(1,2)), (F(1,50), F(-1,3))]
for G, x in cases:
    c, d = 1 - x, 1 + x; K = 2 / G - 1; kc = c / G - c / 2; kd = d / G - d / 2
    A0 = d / G + kc; B0 = c / G + kd; A1 = 4 * max(c, d) / (G * K); As = max(A0, B0, A1)
    bad = 0; orbits = 0; entries = 0; maxneed = 0
    for trial in range(40):
        w = F(random.randint(-3000, 3000), 100); u = F(random.randint(-30000, 30000), 100)
        side = None; amps = []
        for n in range(400000):
            s = w + G * u + x; sg = 1 if s >= 0 else -1
            if side is not None and sg != side:
                amps.append(w - kc if sg == 1 else -(w + kd))
                if len(amps) > 60: break
            side = sg; w, u = w + x - sg, u + w + x - sg
        orbits += 1; entries += len(amps)
        a = [abs(t) for t in amps]
        for i in range(len(a) - 1):
            if a[i] > As and not (a[i + 1] < max(As, a[i] - K / 2)): bad += 1
            if a[i] <= As and not a[i + 1] <= As: bad += 1
        if a:
            lim = int(2 * max(a[0], As) / K) + 1
            first = next((i for i, t in enumerate(a) if t <= As), None)
            if first is None or first > lim: bad += 1
            else: maxneed = max(maxneed, first)
    print(f"G={G} x={x}: A*={float(As):.2f}, {orbits} orbits, {entries} entries, violations {bad}, max entries needed {maxneed}")
