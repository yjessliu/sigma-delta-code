# Boundary graph of the fibres F_1, F_2 of the cat-map strip example; exact arithmetic in Q(sqrt5).
# State (z, J): z in Z^2 \ {0}, J an open cell of u0 (between consecutive points of P ∪ (P + u(z))), with
# u0 in X and u0 - u(z) in X. B_(z,J) := F_b ∩ (F_c + s(z)), b = cell(u0), c = cell(u0 - u(z)).
# Edge (z,J) -> (z',J') iff J' ⊂ f(J), z' = M z + tau_j - tau_j'  (j = branch(u0), j' = branch(u0 - u(z))),
# carrying the map x -> mu x + s(tau_j).
from cat_exact import *
import numpy as np
P = sorted({-IPHI, Q5(0), mu, 2 * mu, Q5(1)}, key=float)
Mm = [[2, 1], [1, 1]]
def fmap(u, j): return LAM * u + uf(TAU[j])
def mid(a, b): return (a + b) / 2
def cells_for(z):
    uz = uf(z); lo = max(-IPHI, -IPHI + uz, key=float); hi = min(Q5(1), Q5(1) + uz, key=float)
    if not lo < hi: return []
    pts = sorted({p for p in P} | {p + uz for p in P}, key=float)
    pts = [p for p in pts if lo <= p <= hi]
    if pts[0] != lo: pts = [lo] + pts
    if pts[-1] != hi: pts = pts + [hi]
    return [(pts[k], pts[k + 1]) for k in range(len(pts) - 1) if pts[k] < pts[k + 1]]
# candidate z: hull overlap and u-overlap
Z = []
for z1 in range(-6, 7):
    for z2 in range(-6, 7):
        if (z1, z2) == (0, 0): continue
        z = (z1, z2); sz = sf(z)
        ok = any((HULL[b][0] <= HULL[c][1] + sz) and (HULL[c][0] + sz <= HULL[b][1]) for b in (1, 2) for c in (1, 2))
        if ok and cells_for(z): Z.append(z)
states = []
for z in Z:
    for J in cells_for(z):
        m = mid(*J); b, c = cell(m), cell(m - uf(z))
        if HULL[b][0] <= HULL[c][1] + sf(z) and HULL[c][0] + sf(z) <= HULL[b][1]:
            states.append((z, J))
idx = {st: k for k, st in enumerate(states)}
edges = []
for (z, J) in states:
    m = mid(*J); j = branch(m); jp = branch(m - uf(z))
    zn = (Mm[0][0] * z[0] + Mm[0][1] * z[1] + TAU[j][0] - TAU[jp][0], Mm[1][0] * z[0] + Mm[1][1] * z[1] + TAU[j][1] - TAU[jp][1])
    if zn == (0, 0): continue
    a, b_ = fmap(J[0], j), fmap(J[1], j)  # image interval (open)
    for (z2, J2) in states:
        if z2 == zn and a <= J2[0] and J2[1] <= b_:
            edges.append((idx[(z, J)], idx[(z2, J2)], j))
n = len(states); A = np.zeros((n, n), dtype=int)
for s_, t_, j in edges: A[s_, t_] += 1
print("states", n, "edges", len(edges))
# strongly connected components
import sys; sys.setrecursionlimit(10000)
adj = [[] for _ in range(n)]
for s_, t_, _ in edges: adj[s_].append(t_)
index = {}; low = {}; st = []; on = set(); comps = []; cnt = [0]
def sc(v):
    index[v] = low[v] = cnt[0]; cnt[0] += 1; st.append(v); on.add(v)
    for w in adj[v]:
        if w not in index: sc(w); low[v] = min(low[v], low[w])
        elif w in on: low[v] = min(low[v], index[w])
    if low[v] == index[v]:
        comp = []
        while True:
            w = st.pop(); on.discard(w); comp.append(w)
            if w == v: break
        comps.append(comp)
for v in range(n):
    if v not in index: sc(v)
res = []
for comp in comps:
    sub = A[np.ix_(comp, comp)]
    if sub.sum() == 0: continue
    r = max(abs(np.linalg.eigvals(sub)))
    res.append((r, comp))
res.sort(key=lambda x: -x[0])
for r, comp in res[:6]:
    sub = sympy.Matrix(A[np.ix_(comp, comp)].tolist()); x = sympy.symbols('x')
    cp = sympy.factor(sub.charpoly(x).as_expr())
    print(f"component size {len(comp)}, spectral radius {r:.6f}, dim = {np.log(r)/np.log(float(LAM)):.6f}; charpoly {cp}")
    print("   states:", [(states[k][0], (round(float(states[k][1][0]), 4), round(float(states[k][1][1]), 4))) for k in comp][:12])
import pickle
pickle.dump({"states": [(z, (float(J[0]), float(J[1]))) for z, J in states], "edges": edges, "comps": [c for _, c in res]},
            open("catgraph.pkl", "wb"))
