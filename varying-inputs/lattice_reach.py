#!/usr/bin/env python3
"""Supports: the remark after Theorem B of the note "varying inputs" (the bound of Theorem B is nearly sharp:
with inputs in (1/800)Z, |x| <= 61/400, the orbit from zero reaches |u| = 5.42125).  Needs numpy and about 3.6 GB of RAM; about 3 minutes.

The EXACT set of states reachable from zero when every input is a multiple
of h = 1/H with |x| <= mu = m h (exhaustive over all such input sequences; integers only).  Lattice point (i, r):
w = i h, v = u - w = r h.  Step: j = i + d - qH (|d| <= m), r' = i + r, with q = +1 iff u' = (j + r') h >= -1,
q = -1 iff u' < 1.  Gives a true lower bound for the largest |u| reachable, to set against the proved upper bound.
usage: lattice_reach.py MU_NUM MU_DEN H   (H <= 800; larger H needs several GB)"""
import sys, numpy as np
num, den, H = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
m = num * H // den
assert num * H % den == 0
WMAX, VMAX = 5, 8
nw, nv = 2 * WMAX * H, 2 * VMAX * H
oi, orr = WMAX * H, VMAX * H
S = np.zeros((nw, nv), dtype=bool); S[oi, orr] = True
I = np.arange(nw)[:, None] - oi; R = np.arange(nv)[None, :] - orr
mp = (I + R >= -H); mm = (I + R <= H - 1)
it = 0
while True:
    it += 1
    T = np.zeros_like(S)
    for a_ in np.nonzero(S.any(axis=1))[0]:
        i = a_ - oi; col = S[a_]; nz = np.nonzero(col)[0]
        lo = nz[0] + i; L = nz[-1] - nz[0] + 1
        if lo < 1 or lo + L >= nv - 1: print("left the window (v) at pass", it); sys.exit(1)
        T[a_, lo:lo + L] |= col[nz[0]:nz[-1] + 1]
    c = np.zeros((nw + 1, nv), dtype=np.int32); np.cumsum(T, axis=0, out=c[1:])
    idx = np.arange(nw); D = (c[np.clip(idx + m + 1, 0, nw)] - c[np.clip(idx - m, 0, nw)]) > 0
    if D[:H + m + 2].any() or D[-(H + m + 2):].any(): print("left the window (w) at pass", it); sys.exit(1)
    N = S.copy()
    P = np.zeros_like(S); P[:-H] = D[H:]; P &= mp; N |= P
    P = np.zeros_like(S); P[H:] = D[:-H]; P &= mm; N |= P
    if (N == S).all(): break
    S = N
ii, rr = np.nonzero(S); i = ii - oi; r = rr - orr; uu = i + r
print(f"lattice 1/{H}, mu = {num}/{den}: reachable set is finite, {len(i)} states, closed after {it} passes; "
      f"max |w| = {abs(i).max()}/{H} = {abs(i).max()/H:.5f}, max |u| = {abs(uu).max()}/{H} = {abs(uu).max()/H:.5f}")
