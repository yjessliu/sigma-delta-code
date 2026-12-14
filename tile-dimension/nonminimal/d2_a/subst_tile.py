# General pipeline: 2-letter unimodular Pisot substitution -> planar strip map in GT's class -> exact fibre GIFS,
# exact area bound (m = 1 check), exact boundary graph, boundary dimension of the fibres.
import sys, math, itertools, numpy as np, sympy
import qd; from qd import QD
from fractions import Fraction as F
def sqfree(n):
    k = 1; m = n; f = 2
    while f * f <= m:
        while m % (f * f) == 0: m //= f * f; k *= f
        f += 1
    return m, k
def setup(sub):
    M = [[sub[0].count('1'), sub[1].count('1')], [sub[0].count('2'), sub[1].count('2')]]
    t = M[0][0] + M[1][1]; det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    assert abs(det) == 1
    disc = t * t - 4 * det; Dsf, k = sqfree(disc); qd.set_D(Dsf)
    rt = QD(0, k)                                  # sqrt(disc)
    lam = (QD(t) + rt) / 2; mu = (QD(t) - rt) / 2
    assert float(lam) > 1 and abs(float(mu)) < 1
    # left eigenvectors (row vectors r with r M = ev r), normalised r[0] = 1:  r = (1, y): M[0][0] + y M[1][0] = ev
    def lefte(ev): return (QD(1), (ev - M[0][0]) / M[1][0])
    u = lefte(lam); s = lefte(mu)
    if float(u[1]) < 0: raise ValueError("PF vector not positive?")
    return M, lam, mu, u, s
def build(sub):
    M, lam, mu, u, s = setup(sub)
    uf = lambda z: u[0] * z[0] + u[1] * z[1]; sf = lambda z: s[0] * z[0] + s[1] * z[1]
    ell = {1: u[0], 2: u[1]}
    off = {1: (0, 0), 2: (0, -1)}
    X = {1: (QD(0), ell[1]), 2: (-ell[2], QD(0))}
    branches = []   # (lo, hi, tau, source box b, target box c) in shifted u-coordinates
    for b in (1, 2):
        w = sub[b - 1]; pre = [0, 0]
        for ch in w:
            c = int(ch); lp = tuple(pre)
            ulo = (uf(lp)) / lam + X[b][0]; uhi = (uf(lp) + ell[c]) / lam + X[b][0]
            Mo = (M[0][0] * off[b][0] + M[0][1] * off[b][1], M[1][0] * off[b][0] + M[1][1] * off[b][1])
            tau = (-Mo[0] - lp[0] + off[c][0], -Mo[1] - lp[1] + off[c][1])
            branches.append((ulo, uhi, tau, b, c))
            pre[c - 1] += 1
    branches.sort(key=lambda r: float(r[0]))
    # sanity: branches tile [X2 lo, X1 hi) and images land on target boxes
    for k in range(len(branches) - 1): assert branches[k][1] == branches[k + 1][0]
    for (lo, hi, tau, b, c) in branches:
        assert lam * lo + uf(tau) == X[c][0] and lam * hi + uf(tau) == X[c][1]
    gifs = {1: [], 2: []}
    for (lo, hi, tau, b, c) in branches: gifs[c].append((b, sf(tau)))
    return dict(M=M, lam=lam, mu=mu, u=u, s=s, uf=uf, sf=sf, X=X, br=branches, gifs=gifs, ell=ell)
def hulls(S, iters=200):
    mu = S["mu"]; g = S["gifs"]; h = {1: (0.0, 0.0), 2: (0.0, 0.0)}
    for _ in range(iters):  # float iteration to guess hull, then verify exactly with Q(sqrt D) candidates
        h = {a: (min(min(float(mu) * h[b][0], float(mu) * h[b][1]) + float(t) for (b, t) in g[a]),
                 max(max(float(mu) * h[b][0], float(mu) * h[b][1]) + float(t) for (b, t) in g[a])) for a in (1, 2)}
    return h
def exact_hulls(S):
    # hull endpoints are fixed points of compositions; get them exactly by solving the max/min recursion with chosen argmax maps
    mu = S["mu"]; g = S["gifs"]; hf = hulls(S)
    # choose, for each endpoint, the realising map; then solve linear system exactly
    var = [(a, e) for a in (1, 2) for e in (0, 1)]  # e=0 min, e=1 max
    choice = {}
    for a in (1, 2):
        for e in (0, 1):
            best = None
            for (b, t) in g[a]:
                for ee in (0, 1):
                    val = float(mu) * hf[b][ee] + float(t)
                    if best is None or (val < best[0] if e == 0 else val > best[0]): best = (val, b, ee, t)
            choice[(a, e)] = best
    # solve x_(a,e) = mu x_(b,ee) + t
    n = 4; idx = {v: k for k, v in enumerate(var)}
    A = [[QD(0)] * n for _ in range(n)]; rhs = [QD(0)] * n
    for v in var:
        _, b, ee, t = choice[v]; A[idx[v]][idx[v]] = A[idx[v]][idx[v]] + 1; A[idx[v]][idx[(b, ee)]] = A[idx[v]][idx[(b, ee)]] - mu; rhs[idx[v]] = t
    # Gaussian elimination
    for col in range(n):
        piv = next(r for r in range(col, n) if not A[r][col] == QD(0)); A[col], A[piv] = A[piv], A[col]; rhs[col], rhs[piv] = rhs[piv], rhs[col]
        for r in range(n):
            if r != col and not A[r][col] == QD(0):
                fct = A[r][col] / A[col][col]
                A[r] = [A[r][k] - fct * A[col][k] for k in range(n)]; rhs[r] = rhs[r] - fct * rhs[col]
    x = {v: rhs[idx[v]] / A[idx[v]][idx[v]] for v in var}
    H = {a: (x[(a, 0)], x[(a, 1)]) for a in (1, 2)}
    # verify invariance exactly
    for a in (1, 2):
        for (b, t) in g[a]:
            p, q = mu * H[b][0] + t, mu * H[b][1] + t
            lo, hi = (p, q) if p <= q else (q, p)
            assert lo >= H[a][0] and hi <= H[a][1]
    return H
def area_bound(S, H, n):
    mu = S["mu"]; g = S["gifs"]; cur = {b: [H[b]] for b in (1, 2)}
    for _ in range(n):
        new = {}
        for a in (1, 2):
            iv = []
            for (b, t) in g[a]:
                for (lo, hi) in cur[b]:
                    p, q = mu * lo + t, mu * hi + t; iv.append((p, q) if p <= q else (q, p))
            new[a] = iv
        cur = new
    def ulen(iv):
        import functools; iv = sorted(iv, key=functools.cmp_to_key(lambda p, q: (p[0] - q[0]).sign())); tot = QD(0); a, b = iv[0]
        for lo, hi in iv[1:]:
            if lo > b: tot = tot + (b - a); a, b = lo, hi
            elif hi > b: b = hi
        return tot + (b - a)
    u, s = S["u"], S["s"]; det = u[0] * s[1] - u[1] * s[0]; det = det if det.sign() > 0 else -det
    return (S["ell"][1] * ulen(cur[1]) + S["ell"][2] * ulen(cur[2])) / det
def boundary_graph(S, H):
    lam, mu, uf, sf, X, br = S["lam"], S["mu"], S["uf"], S["sf"], S["X"], S["br"]
    M = S["M"]
    P = sorted({r[0] for r in br} | {br[-1][1]}, key=float)
    lo_all, hi_all = P[0], P[-1]
    def branch(x): return next(k for k, r in enumerate(br) if r[0] <= x < r[1])
    def cellof(x): return 2 if x < 0 else 1
    W = float(hi_all - lo_all)
    sp = max(float(H[1][1]), float(H[2][1])) - min(float(H[1][0]), float(H[2][0]))
    def cells_for(z):
        uz = uf(z); lo = max(lo_all, lo_all + uz, key=float); hi = min(hi_all, hi_all + uz, key=float)
        if not lo < hi: return []
        pts = sorted({p for p in P if lo <= p <= hi} | {p + uz for p in P if lo <= p + uz <= hi} | {lo, hi}, key=float)
        return [(pts[k], pts[k + 1]) for k in range(len(pts) - 1) if pts[k] < pts[k + 1]]
    # enumerate z with |u(z)| < W and |s(z)| <= sp
    Z = []; R = 1
    uu, ss = S["u"], S["s"]
    Bm = np.array([[float(uu[0]), float(uu[1])], [float(ss[0]), float(ss[1])]]); Binv = np.linalg.inv(Bm)
    corners = [Binv @ np.array([a, b]) for a in (-W, W) for b in (-sp, sp)]
    zmax = int(max(abs(c).max() for c in corners)) + 2
    for z1 in range(-zmax, zmax + 1):
        for z2 in range(-zmax, zmax + 1):
            if (z1, z2) == (0, 0): continue
            if abs(float(uf((z1, z2)))) < W + 1e-6 and abs(float(sf((z1, z2)))) <= sp + 1e-6: Z.append((z1, z2))  # float prefilter with margin; exact tests follow
    states = []
    for z in Z:
        for J in cells_for(z):
            m = (J[0] + J[1]) / 2; b, c = cellof(m), cellof(m - uf(z))
            if H[b][0] <= H[c][1] + sf(z) and H[c][0] + sf(z) <= H[b][1]: states.append((z, J))
    idx = {st: k for k, st in enumerate(states)}; byz = {}
    for st in states: byz.setdefault(st[0], []).append(st)
    edges = []
    for (z, J) in states:
        m = (J[0] + J[1]) / 2; j = branch(m); jp = branch(m - uf(z)); t, tp = br[j][2], br[jp][2]
        zn = (M[0][0] * z[0] + M[0][1] * z[1] + t[0] - tp[0], M[1][0] * z[0] + M[1][1] * z[1] + t[1] - tp[1])
        if zn == (0, 0) or zn not in byz: continue
        a, b_ = lam * J[0] + uf(t), lam * J[1] + uf(t)
        for (z2, J2) in byz[zn]:
            if a <= J2[0] and J2[1] <= b_: edges.append((idx[(z, J)], idx[(z2, J2)], j))
    return states, edges
def components(n, edges):
    adj = [[] for _ in range(n)]
    for a, b, _ in edges: adj[a].append(b)
    sys.setrecursionlimit(100000); index = {}; low = {}; st = []; on = set(); comps = []; cnt = [0]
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
    return comps
def analyse(sub, exact_poly=False, verbose=True):
    S = build(sub); H = exact_hulls(S)
    ab = None
    for n in range(1, 9):
        ab = area_bound(S, H, n)
        if ab < 2: break
    states, edges = boundary_graph(S, H)
    n = len(states); A = np.zeros((n, n))
    for a, b, _ in edges: A[a, b] += 1
    best = 0.0; bestcomp = None
    for comp in components(n, edges):
        sub_ = A[np.ix_(comp, comp)]
        if sub_.sum() == 0: continue
        r = max(abs(np.linalg.eigvals(sub_)))
        if r > best: best, bestcomp = r, comp
    lam = float(S["lam"]); dim = math.log(best) / math.log(lam) if best > 1 else 0.0
    poly = None
    if exact_poly and bestcomp:
        x = sympy.symbols('x'); poly = sympy.factor(sympy.Matrix(A[np.ix_(bestcomp, bestcomp)].astype(int).tolist()).charpoly(x).as_expr())
    if verbose:
        print(f"{sub}: M={S['M']} lam={lam:.4f} area<= {float(ab):.4f} (m=1 certified: {ab < 2}) states={n} rho={best:.6f} dim dF={dim:.6f}" + (f" poly={poly}" if poly is not None else ""))
    return dict(dim=dim, rho=best, m1=(ab < 2), S=S, H=H, poly=poly)
if __name__ == "__main__":
    for sub in [("112", "21"), ("12", "1"), ("121", "12"), ("211", "12")]:
        analyse(sub, exact_poly=True)
