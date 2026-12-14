# Survey: boundary dimension of the fibres for all 2-letter substitutions with a given incidence matrix.
import itertools, sys, time, math
from subst_tile import analyse
def words(n1, n2):
    for pos in itertools.combinations(range(n1 + n2), n2):
        w = ['1'] * (n1 + n2)
        for p in pos: w[p] = '2'
        yield ''.join(w)
if __name__ == "__main__":
  pass
mats = [[[2, 1], [1, 1]], [[3, 1], [1, 0]], [[1, 1], [2, 1]], [[2, 1], [3, 2]], [[3, 2], [1, 1]], [[4, 1], [1, 0]], [[3, 1], [2, 1]],
        [[2, 3], [1, 2]], [[5, 1], [1, 0]], [[4, 3], [1, 1]], [[3, 1], [5, 2]]]
if __name__ == '__main__':
    if len(sys.argv) > 1: mats = mats[:int(sys.argv[1])]
    for M in mats:
        a, b = M[0]; c, d = M[1]
        t0 = time.time(); res = []
        for w1 in words(a, c):
            for w2 in words(b, d):
                try:
                    r = analyse((w1, w2), verbose=False); res.append((r["dim"], r["m1"], w1, w2))
                except Exception as e:
                    res.append((float('nan'), False, w1, w2))
        res.sort(key=lambda x: -(x[0] if x[0] == x[0] else -1))
        lam = (a + d + math.sqrt((a + d) ** 2 - 4 * (a * d - b * c))) / 2
        print(f"M={M} lam={lam:.4f}  n={len(res)}  m=1 certified for {sum(r[1] for r in res)};  top dims:",
              [(round(r[0], 4), r[2], r[3]) for r in res[:4]], " #dim0:", sum(1 for r in res if r[0] == 0), f"({time.time()-t0:.0f}s)", flush=True)
