# Exact certificate: spectral radius of every component of the boundary graph via sympy (Sturm root counting).
# If rho < lam then all overlaps F_b ∩ (F_c + s(z)) are null, so m = 1 (covering direction of Lemma B2 holds for any m).
import sys, math, numpy as np, sympy
from fractions import Fraction as F
from qd import QD
from subst_tile import build, exact_hulls, boundary_graph, components
def certify(sub):
    S = build(sub); H = exact_hulls(S); states, edges = boundary_graph(S, H)
    n = len(states); A = np.zeros((n, n), dtype=int)
    for a, b, _ in edges: A[a, b] += 1
    x = sympy.symbols('x'); lamf = float(S["lam"])
    lam_lo = F(lamf).limit_denominator(10**12)
    while not (S['lam'] > QD(lam_lo)): lam_lo -= F(1, 10**11)
    assert S['lam'] > QD(lam_lo)  # exact
    best = (0, None)
    for comp in components(n, edges):
        sub_ = A[np.ix_(comp, comp)]
        if sub_.sum() == 0: continue
        p = sympy.Poly(sympy.Matrix(sub_.tolist()).charpoly(x).as_expr(), x)
        above = p.count_roots(sympy.Rational(lam_lo.numerator, lam_lo.denominator), None)
        assert above == 0, "component with rho >= lam"
        r = max(abs(np.linalg.eigvals(sub_.astype(float))))
        if r > best[0]: best = (r, sympy.factor(p.as_expr()))
    d = math.log(best[0]) / math.log(lamf) if best[0] > 1 else 0
    print(f"{sub}: M={S['M']} lam={lamf:.5f} rho={best[0]:.6f} < lam (certified) => m=1; dim dF={d:.6f}; 1+d={1+d:.6f}", flush=True)
    return d
if __name__ == "__main__":
    for sub in [("112", "21"), ("122", "21"), ("11122", "21")] + [("1" * k + "2" * (k - 1), "21") for k in (4, 5, 6)]:
        try: certify(sub)
        except Exception as e: print(sub, "ERR", e, flush=True)
