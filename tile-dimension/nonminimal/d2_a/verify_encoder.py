# Exact verification that the octagon K is invariant for GT's golden ratio encoder, eta = (7/5, 4/5).
from qsqrt5 import *; from polyexact import *; from fractions import Fraction as F
import sys
def std(u, s):  # eigen (u, s) -> standard v, u = v1 + v2/phi, s = v1 - phi v2
    v2 = (u - s) / SQ5; v1 = u - v2 / PHI; return (v1, v2)
eta = (Q5(F(7, 5)), Q5(F(4, 5)))
L = [[1, 1], [1, 0]]
def line_pt(n, c, sv):  # point with n.v = c, s(v) = sv
    det = n[0] * (-PHI) - n[1]
    v1 = (c * (-PHI) - n[1] * sv) / det; v2 = (n[0] * sv - c) / det; return (v1, v2)
A0C = ((Q5(F(4, 5)), Q5(F(3, 5))), Q5(1)); A1C = ((Q5(F(4, 5)), Q5(F(3, 5))), Q5(F(1, 5)))
A1A0C = ((Q5(F(3, 5)), Q5(F(1, 5))), Q5(F(2, 5))); A0A1C = ((Q5(F(3, 5)), Q5(F(1, 5))), Q5(F(1, 5)))
one, zero, mip, mp = Q5(1), Q5(0), -IPHI, -PHI
Q1 = [line_pt(*A0A1C, zero), line_pt(*A0C, zero), line_pt(*A0C, one), line_pt(*A0A1C, one)]
Q2 = [line_pt(*A1C, mip), line_pt(*A0C, mip), line_pt(*A0C, zero), line_pt(*A1C, zero)]
Q3 = [line_pt(*A1C, mp), line_pt(*A1A0C, mp), line_pt(*A1A0C, mip), line_pt(*A1C, mip)]
K = [Q1, Q2, Q3]
aK = sum((absarea(q) for q in K), Q5(0)); print("area K =", aK)
imgs = {0: [], 1: []}
for q in K:
    for i in (0, 1):
        part = clip(q, eta, Q5(1)) if i == 0 else clip(q, (-eta[0], -eta[1]), Q5(-1))
        if len(part) >= 3 and absarea(part).sign() > 0:
            imgs[i].append(affine(part, L, (Q5(-i), Q5(0))))
tot = Q5(0); ok = True
for i in (0, 1):
    for P in imgs[i]:
        aP = absarea(P); cov = sum((absarea(inter(P, q)) for q in K if inter(P, q)), Q5(0))
        tot = tot + aP
        if not cov == aP: ok = False; print("NOT contained", i, float(aP), float(cov))
for P in imgs[0]:
    for R in imgs[1]:
        I = inter(P, R)
        if I and absarea(I).sign() != 0: ok = False; print("overlap", float(absarea(I)))
print("images contained in K and disjoint across branches:", ok, "; total image area =", tot)
print("vertices (u,s) float:", [[(round(float(p[0] + p[1] / PHI), 4), round(float(p[0] - PHI * p[1]), 4)) for p in q] for q in K])
print("vertices standard exact:", K)
