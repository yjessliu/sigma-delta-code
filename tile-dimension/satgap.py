# Gap check for the drift argument of the zone-Z lemma (gamma = 1/2, x = 4/5), exact Fractions.
# X_0 = exact fixed set of the box iteration at r = 0 (outer.py). Main part = the 11 pieces listed in certZero.py;
# satellites = all other pieces (20 intervals and 2 points). For each line class k mod 10 (one circle of the torus,
# coordinate u mod 2), project the closed 1/10-neighbourhoods of the satellites on lines k = class mod 10 to u mod 2 and
# report the longest arc they miss. The drift argument needs this to exceed 20|r| <= 1/10 in every class.
from fractions import Fraction as F
from outer import run
_, X0, fx = run(F(0), F(-15, 2), F(51, 10), F(-140), F(60), 5000); assert fx
MAIN = {0: [(1, 3)], 1: [(1, 3)], 2: [(F(4, 5), F(14, 5))], 3: [(F(2, 5), F(12, 5))], 4: [(F(-1, 5), F(9, 5))], 5: [(0, 1)],
        -5: [(-1, 0)], -4: [(-1, 1)], -3: [(F(-1, 5), F(9, 5))], -2: [(F(2, 5), F(12, 5))], -1: [(F(4, 5), F(14, 5))]}
MAIN = {j: [(F(a), F(b)) for a, b in L] for j, L in MAIN.items()}
SAT = {j: [p for p in X0[j] if p not in MAIN.get(j, [])] for j in X0}
npieces = sum(len(L) for L in X0.values()); length = sum(b - a for L in X0.values() for a, b in L)
nsat = sum(len(L) for L in SAT.values()); npts = sum(1 for L in SAT.values() for a, b in L if a == b)
print("X_0: pieces", npieces, "length", length, "| main pieces", sum(len(L) for L in MAIN.values()),
      "length", sum(b - a for L in MAIN.values() for a, b in L), "| satellites", nsat - npts, "intervals +", npts, "points")
gapmin = None; h = F(1, 10)
for cls in range(10):
    arcs = []
    for j, L in SAT.items():
        if j % 10 != cls: continue
        for a, b in L:
            lo, hi = a - h, b + h
            if hi - lo >= 2: arcs.append((F(0), F(2))); continue
            lo2 = lo % 2; hi2 = lo2 + (hi - lo)
            if hi2 <= 2: arcs.append((lo2, hi2))
            else: arcs.append((lo2, F(2))); arcs.append((F(0), hi2 - 2))
    arcs.sort()
    # longest uncovered arc on the circle R/2Z
    if not arcs: gap = F(2)
    else:
        merged = []
        for a, b in arcs:
            if merged and a <= merged[-1][1]: merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else: merged.append((a, b))
        gaps = [merged[i + 1][0] - merged[i][1] for i in range(len(merged) - 1)]
        gaps.append(merged[0][0] + 2 - merged[-1][1])
        gap = max(gaps)
    print("line class", cls, "longest arc missed by the 1/10-neighbourhood of the satellites:", gap)
    gapmin = gap if gapmin is None else min(gapmin, gap)
print("RESULT minimum over classes:", gapmin, "(drift step 20|r| <= 1/10)")
