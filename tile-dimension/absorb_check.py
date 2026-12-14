# Test of the absorption lemma for rule q = sign(w + G*u + x), 0 < G < 2 (exact Fractions).
# Checks along random orbits: (beta+K)^2 < alpha^2 + 4c/G (plus entry -> next minus entry),
#                             (alpha'+K)^2 < beta^2 + 4d/G (minus entry -> next plus entry),
# with c = 1-x, d = 1+x, K = 2/G - 1, alpha = w0 - (c/G - c/2), beta = -(w1 + d/G - d/2);
# and the entry bounds alpha > -d/G - (c/G - c/2), beta > -c/G - (d/G - d/2).
import sys, random
from fractions import Fraction as F
G = F(sys.argv[1]); xs = [F(s) for s in sys.argv[2:]]
random.seed(7)
for x in xs:
    c, d = 1 - x, 1 + x; K = 2 / G - 1; kc = c / G - c / 2; kd = d / G - d / 2
    viol = 0; checks = 0; worst = None; maxamp_late = F(0)
    for trial in range(300):
        w = F(random.randint(-4000, 4000), 100); u = F(random.randint(-40000, 40000), 100)
        side = None; last = None; n_ent = 0
        for n in range(4000):
            s = w + G * u + x
            sg = 1 if s >= 0 else -1
            if side is not None and sg != side:
                if sg == 1:   # plus entry
                    a = w - kc; checks += 1
                    if not (a > -d / G - kc): viol += 1
                    if last and last[0] == 'm':
                        b = last[1]; checks += 1
                        if not ((a + K) ** 2 < b * b + 4 * d / G): viol += 1
                        gap = b * b + 4 * d / G - (a + K) ** 2
                        worst = gap if worst is None or gap < worst else worst
                    last = ('p', a); n_ent += 1
                    if n > 3000: maxamp_late = max(maxamp_late, abs(a))
                else:
                    b = -(w + kd); checks += 1
                    if not (b > -c / G - kd): viol += 1
                    if last and last[0] == 'p':
                        a = last[1]; checks += 1
                        if not ((b + K) ** 2 < a * a + 4 * c / G): viol += 1
                        gap = a * a + 4 * c / G - (b + K) ** 2
                        worst = gap if worst is None or gap < worst else worst
                    last = ('m', b); n_ent += 1
                    if n > 3000: maxamp_late = max(maxamp_late, abs(b))
            side = sg
            w, u = w + x - sg, u + w + x - sg
    print(f"G={G} x={x}: {checks} checks, {viol} violations, smallest slack {float(worst):.3e}, late max amplitude {float(maxamp_late):.3f}")
