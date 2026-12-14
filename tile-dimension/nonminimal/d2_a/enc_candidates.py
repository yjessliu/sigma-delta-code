from qsqrt5 import *
from fractions import Fraction as F
L = [[1, 1], [1, 0]]; Linv_T = [[0, 1], [1, -1]]  # L^{-1} = [[0,1],[1,-1]], symmetric so L^{-T} = L^{-1}
def img_line(n, c, t):
    m = (Linv_T[0][0] * n[0] + Linv_T[0][1] * n[1], Linv_T[1][0] * n[0] + Linv_T[1][1] * n[1])
    return m, c + m[0] * t[0] + m[1] * t[1]
cut = ((F(7, 5), F(4, 5)), F(1))
lines = {"C": cut}
for i in (0, 1):
    lines[f"A{i}C"] = img_line(*cut, (-i, 0))
    for j in (0, 1): lines[f"A{j}A{i}C"] = img_line(*lines[f"A{i}C"], (-j, 0))
levels = {"1": Q5(1), "0": Q5(0), "-1/phi": -IPHI, "-phi": -PHI}
for name, (n, c) in lines.items():
    row = []
    for ln, sv in levels.items():
        # solve n.v = c, v1 - phi v2 = sv
        det = Q5(n[0]) * (-PHI) - Q5(n[1])
        v1 = (Q5(c) * (-PHI) - Q5(n[1]) * sv) / det; v2 = (Q5(n[0]) * sv - Q5(c)) / det
        u = v1 + v2 / PHI
        row.append(f"s={ln}: u={float(u):.4f}")
    print(name, n, c, " | ".join(row))
