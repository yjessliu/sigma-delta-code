#!/usr/bin/env python3
"""Supports: Table (oversampling factors lambda) of the note "varying inputs", and the comparison with the
thresholds of Joy, Krahmer and Lupoli (JKL).

Oversampling thresholds (sampling rate / Nyquist rate) for f in PW_1, ||f||_inf <= mu, and the Theorem A slew bound.
Theorem A (Cor. band):  lambda >= 84 pi mu / (1-mu)^3.
Theorem E (Cor. bandE): lambda >= pi mu / delta at (mu, delta) = (0.3, 0.05), (0.5, 0.04), (0.8, 0.02); zero state only.
JKL (arXiv 2605.17127, Theorem 'Stability for bandlimited signals', source line 1675), filter parameter k >= 3
(a modified second-order filter, not the greedy rule), needs mu < 1 - e^2/(k+1)^2; for mu <= 1 - 2/k no oversampling:
   lambda_0 = 16 e mu / ( k (1-mu) (1 - e^2/(k+1)^2 - mu) )   as printed (Bernstein step written ||f'|| <= ||f||);
   with the factor pi restored in the Bernstein step (||f'|| <= pi ||f||) the threshold is pi * lambda_0."""
import math
e, pi = math.e, math.pi
def thmA(mu): return 84*pi*mu/(1-mu)**3
def jkl(mu, k):
    if mu <= 1 - 2/k: return 0.0
    if mu >= 1 - e*e/(k+1)**2: return None
    return 16*e*mu/(k*(1-mu)*(1-e*e/(k+1)**2-mu))
E = {0.3: 0.05, 0.5: 0.04, 0.8: 0.02}
print("Theorem A slew bound (1-mu)^3/84:", {m: (1-m)**3/84 for m in (0.3, 0.5, 0.8)})
print(f"{'mu':>4} {'ThmA':>10} {'ThmE':>8} {'JKLk3':>8} {'JKLk3*pi':>9} {'bestk':>6} {'JKLbest':>8} {'JKLbest*pi':>10}")
for mu in (0.3, 0.5, 0.8):
    j3 = jkl(mu, 3)
    cands = [(jkl(mu, k), k) for k in range(3, 400) if jkl(mu, k) is not None]
    jb, kb = min(cands)
    f = lambda v: "n/a" if v is None else f"{v:.1f}"
    print(f"{mu:>4} {thmA(mu):>10.1f} {pi*mu/E[mu]:>8.2f} {f(j3):>8} {f(None if j3 is None else pi*j3):>9} {kb:>6} {jb:>8.1f} {pi*jb:>10.1f}")
print("JKL k=3 amplitude limit 1 - e^2/16 =", 1 - e*e/16)
print("JKL k=3 at mu=1/2 (as printed, with pi):", jkl(0.5, 3), pi*jkl(0.5, 3), " ours 336 pi =", 336*pi)
