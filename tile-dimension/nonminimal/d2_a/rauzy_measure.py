# Measure of Rauzy pieces for 1->112, 2->21 via level-n cylinder intervals of the GIFS (outer bound) and union length.
import numpy as np
phi = (1 + 5 ** 0.5) / 2; mu = phi ** -2
# GIFS: R1 = mu R1 ∪ (mu R1 + 1) ∪ (mu R2 - phi);  R2 = (mu R1 + 2) ∪ mu R2
maps = {1: [(1, 0.0), (1, 1.0), (2, -phi)], 2: [(1, 2.0), (2, 0.0)]}
hull = {1: (-phi, phi), 2: (0.0, phi ** 2)}
def level(n):
    cur = {b: [hull[b]] for b in (1, 2)}
    for _ in range(n):
        new = {}
        for a in (1, 2):
            iv = []
            for (b, t) in maps[a]:
                iv += [(mu * lo + t, mu * hi + t) for (lo, hi) in cur[b]]
            new[a] = iv
        cur = new
    return cur
def union_len(iv):
    iv = sorted(iv); L = 0; comps = 0; a, b = iv[0]
    for lo, hi in iv[1:]:
        if lo > b + 1e-13: L += b - a; comps += 1; a, b = lo, hi
        else: b = max(b, hi)
    return L + b - a, comps + 1
for n in range(4, 17, 2):
    cur = level(n)
    print(n, {a: union_len(cur[a]) for a in (1, 2)})
