# Exact-arithmetic checks for the note

All scripts use Python 3 (tested with 3.x) and the standard library only (`fractions`, `random`). No floating point
enters any test; irrational numbers are handled exactly in Q(sqrt5) (`q5.py`) or Q(sqrt2) (`qsqrt.py`, and inside
`test_1d_cover.py`). Run every script from this folder; `./run_all.sh` reruns the certificates and checks, `./run_all.sh full` everything. Times are on one laptop core.

Map used throughout: M(w,u) = (w + x - q, u + w + x - q), q = sign(w + gamma*u + x).
Helper modules (no entry point): `geom.py` (exact polygon geometry), `q5.py` (Q(sqrt5), self-test `python3 q5.py`),
`qsqrt.py` (Q(sqrt D)), `fibre.py`, `dual.py`, `fibre_slice.py`.

## polygon_cover.py -- Example "second order, exact computations"
Iterates a parallelogram until the area is exactly 4, checks the result is an invariant polygon K, counts its
boundary edges and slopes, and finds the least N such that every boundary edge lies in the union of
Mbar^j(D cap K), j <= N (D = the threshold line).
Command: `python3 polygon_cover.py GAMMA R KMAX X ...`, where X is a rational like `1/5` or `a,b` meaning a + b*sqrt5.
- `python3 polygon_cover.py 1 3 400 "1/2,-1/10" "1/10,1/10" "0,1/5"` (gamma = 1; x = 1/2 - sqrt5/10, 1/10 + sqrt5/10, 1/sqrt5)
  Expected: 50 edges, slopes 0..11, N = 12 (about 40 s); 166 edges, slopes 0..23, N = 24 (about 80 s);
  322 edges, slopes 0..33, N = 34 (about 3 min).
- `python3 polygon_cover.py 1/2 3 400 "3/5,-1/5"` (gamma = 1/2, x = (3 - sqrt5)/5)
  Expected: 14 edges, slopes -1,0,1,2,3,4, N = 6 (a few seconds).
Each line also prints the number of steps k with K = M^k(P_3), and `invariant=True`.

## test_1d_cover.py, test_1d_longrun.py -- Theorem A in dimension one
Random maps v -> v + alpha + n_i on [c_i, c_{i+1}), alpha irrational in Q(sqrt2), rational cuts c_i, integer n_i.
Iterates a large interval until the image set stabilises, then checks every endpoint lies in Abar^j(cuts in K) and
reports the least N.
- `python3 test_1d_cover.py 2000 1` (2000 maps, seed 1, iteration cap 400; about 40 s).
  Expected: `counts: {'ok': 1941, 'no_stab': 59}` and worst case N = 306 (309 intervals, 346 iterations).
  The 59 maps did not stabilise within the cap: no conclusion for them.
- `python3 test_1d_longrun.py` (same maps, cap 3000; about 40 s).
  Expected: `cap 3000 counts: {'ok': 2000} worst N: 306`.
- Negative control (rational alpha): `python3 test_1d_cover.py 1000 0 rational` (all covered; a weak control).

## absorb_check.py, absorb_check2.py -- inequalities of the absorption lemma (Appendix A)
`absorb_check.py G x1 x2 ...` follows 300 random exact orbits for each x (rule parameter G = gamma) and tests, at every
entry to a half-plane, the Step 3 inequalities and the entry bounds. `absorb_check2.py` (no arguments) tests Steps 4-5
(amplitude drops by at least K/2 while above A*, stays below A* afterwards, reaches A* within the stated number of
entries) in 11 (gamma, x) cases.
- `python3 absorb_check.py 1/2 4/5 0 1/5` and `python3 absorb_check.py 1 0 1/7 -1/2` (about 40 s each).
  Expected: 0 violations in every line; about 0.4M to 1.7M checks per (gamma, x), 7.7M in total over these six cases.
- `python3 absorb_check2.py` (about 10 s). Expected: `violations 0` in all 11 lines.

## persist_check.py -- persistence step of Theorem C on single fibres
At random irrational r0 in Q(sqrt5) computes the invariant slice of the box iteration on the fibre exactly, with the
exact r-slope of every endpoint (`dual.py`), then recomputes directly at r0 + h (h = sqrt5*1e-6 and -sqrt5*1e-7) and
compares with the affine prediction; also checks that the total length is an integer multiple of the circle length.
Command: `python3 persist_check.py [SEED]` (default seed 0; 8 (x, gamma) cases x 6 values of r0 x 2 values of h = 96 tests;
a few minutes).
Expected with seed 0: `persistence tests: 96, mismatches 2, max #intervals 1251`. The two mismatches are
`x=4/5 gamma=1/2 r0=0.100563` (1251 intervals) and `x=2/3 gamma=1 r0=0.331254` (983 intervals), both at h = sqrt5*1e-6.
Explanation: both r0 lie very close to a rational value of r (1/10 and 1/3), where the interval pattern changes at the
nearest rational breakpoint; the perturbation h = sqrt5*1e-6 then crosses it. The pattern matches again at smaller
perturbations (x = 4/5: 1e-7, 1e-8, 1e-9; x = 2/3: 1e-8). So the test confirms persistence on an open r-interval of
very small length near rational r, which is what the theorem asserts; it does not show persistence for h = 1e-6 at
these r0. Other seeds can differ.

## fibre_fan.py (with fibre_slice.py) -- edges piling up over a rational line
For gamma = 1/2, x = 4/5, computes the exact invariant slice of the box iteration (|w| <= 12, |u| <= 30) on the fibre
at r = r* +- sqrt2*10^-k and prints the number of intervals. This is the fixed set of a box iteration, shown to lie in
K cap F_r but not shown to equal it.
Command: `python3 fibre_fan.py R_STAR [K ...]` with R_STAR = `1/10` or `1/20`; default k = 2 3 (a few minutes each).
Expected (k = 4 is slower and did not stabilise within 3000 iterations, so it is left out by default):
- r* = 1/10: 73 and 51 intervals at +-sqrt2*1e-2; 513 and 511 at +-sqrt2*1e-3.
- r* = 1/20: 31, 11 (k = 2) and 31, 55 (k = 3) intervals, so between 11 and 55.

# Section "Rational input: a boundary of box dimension 3/2" (gamma = 1/2, x = 4/5; Theorem D)
Helper modules: `param.py` (exact-rational parametric engine: endpoints a + s*r over an interval of fibres, exact
splitting at sign changes; `python3 param.py LO HI [KMAX]` runs it), `param_fast.py` (integer version, same steps),
`param2.py` (lock-step driver), `outer.py` (single-fibre exact iteration of the closed branches from the box B of
Lemma "a box containing K"), `slice.py` (single irrational fibre in Q(sqrt D)), `qsqrt.py`.
Outputs of the original runs are in `out_rational/`. Times are with several jobs sharing one laptop.

- `python3 boxtest.py` -- sanity check of the box lemma. Expected: `violations 0 extent after transient: w -1.23 1.24 u -1.17 3.92`.
- `python3 outer.py 1/10 5000` -- outer approximation X on the fibre r = 1/10 (Lemma "outer approximation").
  Expected: `k 485 fixed True length 29.0` and the pieces line by line. `python3 outer.py 0 5000`: `k 494 fixed True length 28.0`.
- `python3 structX.py` -- multiplicity table, X = T u S, Mbar(T) = T, distance 2/5 between T and S. Expected:
  `fixed point after 485 steps: True`, `T subset X: True` and True for X = T union S, `Mbar(T)==T: True`,
  `dist(T,S) per line: 2/5`. (It also prints False for Mbar(S) inside S; the note does not use or claim that.)
- `python3 tube.py` -- the tube table (Lemma "tube table"). Expected last line `ALL NORMAL-STEP CLAIMS: True`; thresholds
  at p = 0, 9, 19 at heights -2t, 7/10 - 2t, -13/10 - 2t; smallest |w + u/2 + 4/5| at the corners 0.140.
- `python3 checkcomb.py SEED D N` -- comb law of Theorem "the fan" on N random fibres r = 1/10 + c*sqrt(D). The note's 32
  fibres are `checkcomb.py 2 2 10`, `3 3 8`, `4 5 8`, `7 7 6` (output `out_rational/checkcomb.out`, in this order; 29 exact
  matches, 3 runs with 8|t| > 1/20, which the theorem does not cover; up to 3325 steps; about 15 minutes in all).
- `python3 fan_figure.py > fan.tikz` -- the TikZ data of the fan figure (wedges lying entirely in t < 1/6000 are left out);
  prints to stderr, for t = sqrt2/1000, 2sqrt2/1000, 3sqrt2/1000, that the exact slice agrees with the comb law on
  13/20 <= u <= 5/4 (last line `exact slices disagreeing with the comb law: 0`; several minutes).
- `python3 certA.py 19/200 21/200 600` -- zone A certificate (about 5 min). Expected:
  `RESULT k= 600 intervals 96 failures 0 worst deviation 0.05 eps 9/100` (the deviation 0.05 = 1/20 is what the note uses).
- `python3 certZero.py -1/200 1/200 700` -- zone Z certificate (a few minutes). Expected: one line per sub-interval, each
  with `Zm pieces 11` and the same 11-piece formula, ending `RESULT K= 700 subintervals 33 unclassified 0 invariance checks 33 failures 0`.
- `python3 satgap.py` -- the gap used in the drift argument of zone Z. Expected: `X_0: pieces 33 length 28 | main pieces 11
  length 20 | satellites 20 intervals + 2 points`, a missed arc of length 2/5 in each of the 10 line classes, and
  `RESULT minimum over classes: 2/5`.
- `python3 certM.py 1/200 19/200 1/200 2000` and `python3 certM.py 21/200 39/200 1/200 2000` -- zone M, 18 chunks each
  (about 40-60 s per chunk). Expected: every line `FIXED`, ending `DONE total subintervals 42` and `DONE total subintervals 49`;
  largest k = 630 (chunk [9/100,19/200]), largest maxpieces = 153 (chunk [21/200,11/100]).
- Cross-checks against the single-fibre engine: `python3 r13fast.py LO HI` for a zone-M chunk (e.g. `9/100 19/200`:
  `subintervals 12 samples ok 37 mismatch 0`; `21/200 11/100`: 15, 40, 0; `3/20 31/200`: 1, 5, 0; `1/200 1/100`: 1, 5, 0);
  `python3 r13zero.py` (`RESULT zero samples ok 7 mismatch 0`); `python3 r13param.py 19/200 21/200 600`
  (`RESULT samples ok 27 mismatch 0`).
- Observation "which fibres carry fans", interval counts on irrational fibres r0 + c*sqrt2 from the box |w| <= 8, |u| <= 30:
  `python3 comb.py 1/10 1/200 8 30` (last line `intervals 113 ...`), `1/10 1/400 8 30` (213), `0 C 8 30` for C = +-1/200, +-1/800 (11 each).
- Observation "which fibres carry fans" (not proved): `python3 fanscan.py 4/5 1/2 30` (the 55 fibres a/q with q <= 30;
  output `out_rational/scan_45_half.out`; the column called swap-arcs there is called derange-arcs in the current script)
  and `python3 idscan.py 1 X1,X2,... [W U]` for the standard rule (output `out_rational/idscan_greedy.out`, box W = 12, U = 40).

## nonminimal/ -- Section "Beyond minimal components" (Theorems E, F; strip maps; encoder octagon)
Two independently written sets: `d3_a`, `d2_a` (first set) and `d3_b`, `d2_b` (second set). Run each script from its own
folder. Exact arithmetic in Q(sqrt5) except where stated. Needs numpy/sympy/matplotlib where imported.
- `cd nonminimal/d3_b && python3 tribo_volume_ub.py` -- Theorem E(i), m = 1. FLOATING POINT covering bound (0.2 s).
  Expected last lines: `h=0.005: area(R) <= 3.9361;  lambda_3(K) <= J*area = 1.1868` and `J = 0.30151...`.
- `cd nonminimal/d3_a && python3 check_admissible.py`, `python3 rule13_checks.py` -- finite checks of the greedy tribonacci
  admissibility claim and of T = Kalle-Steiner map on sample points (under 1 s each; 0 mismatches).
- `cd nonminimal/d2_a && python3 cat_exact.py` -- Theorem F(i), hull check and area bounds.
  Expected: `level 2: ... area(K) <= (-1/2+11/10√5) = 1.95967; < 2: True`.
- `cd nonminimal/d2_b && python3 cat_cover.py` -- independent cover of Theorem F's windows; exact area bound and gap counts
  of W_2 (ratios approaching 2.4142) (0.5 s).
- `cd nonminimal/d2_a && python3 cat_boundary.py`; `cd nonminimal/d2_b && python3 cat_bgraph.py` -- Theorem F(iii) boundary
  graphs (exact). Expected: a component with characteristic factor x^2 - 2x - 1; the second script prints 14 nodes.
- `cd nonminimal/d2_a && python3 certify.py` -- Table "strip maps": six rows, each `rho < lam (certified) => m=1` and the
  dimension (about 7 s). `cd nonminimal/d2_b && python3 family_check.py` -- the same six rows recomputed independently,
  with Sturm root counts `roots>= lam: 0` (about 65 s).
- `cd nonminimal/d2_a && python3 verify_encoder.py`; `cd nonminimal/d2_b && python3 enc_exact.py` -- Proposition "the encoder
  tile is an octagon" (exact). Expected: `area K = (1+0√5)`, `images contained in K and disjoint across branches: True`;
  the second prints `... => exact 1-tile`.
- Pictures (not proofs): `d2_a/cat_orbit.py` -> figs/cat_tile.png, `d2_a/enc_eigen.py` -> figs/encoder_1.4_0.8.png
  (shipped as figs/encoder_octagon.png), `rauzy_figure.py` (this folder) -> figs/tribonacci_window.png.
