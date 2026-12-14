"""Rerun test_1d_cover.py (seed 1, 2000 maps) with iteration cap 3000 instead of 400. Run: python3 test_1d_longrun.py"""
import random, test_1d_cover as t
rng = random.Random(1); counts = {}; worstN = 0
for k in range(2000):
    res = t.trial(rng, maxit=3000)
    counts[res[0]] = counts.get(res[0], 0) + 1
    if res[0] == "ok": worstN = max(worstN, res[6])
    if res[0] == "UNCOVERED": print("UNCOVERED", res[1], [str(c) for c in res[2]], res[3])
print("cap 3000 counts:", counts, "worst N:", worstN)
