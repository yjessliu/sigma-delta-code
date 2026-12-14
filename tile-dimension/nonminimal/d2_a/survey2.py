import sys, math, itertools, time
from survey import words
from subst_tile import analyse
mats = [[[3, 1], [2, 1]], [[2, 3], [1, 2]], [[4, 3], [1, 1]], [[3, 4], [2, 3]], [[2, 1], [5, 3]], [[3, 2], [4, 3]]]
for M in mats:
    a, b = M[0]; c, d = M[1]; t0 = time.time(); res = []
    for w1 in words(a, c):
        for w2 in words(b, d):
            try: r = analyse((w1, w2), verbose=False); res.append((r["dim"], r["m1"], w1, w2))
            except Exception as e: res.append((-1, False, w1, w2))
            if time.time() - t0 > 900: break
        if time.time() - t0 > 900: break
    res.sort(key=lambda x: -x[0])
    lam = (a + d + math.sqrt((a + d) ** 2 - 4 * (a * d - b * c))) / 2
    print(f"M={M} lam={lam:.4f} n={len(res)} m1={sum(r[1] for r in res)} top:", [(round(r[0], 4), r[2], r[3], r[1]) for r in res[:3]], f"({time.time()-t0:.0f}s)", flush=True)
