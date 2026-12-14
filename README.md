# Code for notes on second-order one-bit sigma-delta modulators and the tiles of piecewise affine lattice maps

This repository holds the computations behind three mathematical notes:

- **varying-inputs/**: *Greedy second-order sigma-delta modulation with varying inputs* (Jessica Liu, December 2026), aiXiv:2612.04416, https://aixiv.online/abs/2612.04416.
- **nilsystems/**: *Tone-driven sigma-delta converters are nilsystems from every start; chirp-driven ones are not*
  (Jessica Liu, December 2026), aiXiv:2612.04419, https://aixiv.online/abs/2612.04419.
- **tile-dimension/**: *How regular are invariant tiles of piecewise affine lattice maps? An answer to a question of
  Güntürk and Thao* (Jessica Liu, December 2026), aiXiv:2612.04423, https://aixiv.online/abs/2612.04423. See `tile-dimension/README.md`; the folder
  `tile-dimension/nonminimal/` holds the checks for the section beyond minimal components.

Both notes study the second-order one-bit scheme in the state variables of the notes,

    s = w + gamma*u + x,   q = sign(s)  (sign(0) = +1),   w' = w + x - q,   u' = u + w',

with gamma = 1 (the greedy rule) and, in the second note, also gamma = 1/2 (the rule of Daubechies and DeVore).

The scripts are of two kinds, and each script's header says which:

- **Certificates** (exact integer or rational arithmetic; no floating point in a proof step). These are the
  computer-assisted parts of the proofs. Each one prints a line saying what was certified.
- **Illustrations** (floating point, or exact replays of worked examples). They reproduce the numbers printed in the
  notes' examples and remarks; they prove nothing.

Each folder has a `run_all.sh` that reruns everything in that folder:

    cd varying-inputs && ./run_all.sh          # every certificate and example, about 1 minute
    cd varying-inputs && ./run_all.sh full     # adds the exhaustive 1/800 lattice search, about 2-3 minutes more
    cd nilsystems     && ./run_all.sh          # certificates and worked examples, about 1 minute
    cd nilsystems     && ./run_all.sh full     # adds the floating-point illustrations, about 1.5 minutes in all

**Requirements.** Python 3 (tested with 3.12) and numpy (tested with 2.4). The nilsystems folder also needs mpmath
(`tables.py`) and scipy (`moments.py`). Run times below were measured on one laptop. Memory: the first row of Theorem E needs about 2.5 GB of RAM and
`lattice_reach.py` about 3.6 GB; everything else needs less than 1 GB.

---

## varying-inputs/

| Script | What it checks (note's numbering) | Kind | How to run | Expected output | Time |
|---|---|---|---|---|---|
| `verify_invariant.py` | Proposition (an invariant 16-gon): `P_16` is convex, contains 0, and all 40 vertex images lie in it for amplitude 2/25; max \|w\| = 62/25, max \|u\| = 16/5 | certificate | see `run_all.sh` (vertex list as argument) | `OK: P ( 16 vertices ) ... all 40 vertex images lie in P for mu = 2/25` | < 1 s |
| `cell_cover.py` | Theorem B: for \|x_n\| <= 61/400 the orbit from 0 has \|w_n\| <= 3.1725, \|u_n\| <= 5.435 (grid 1/400, 100 rounds, 5 596 342 cells, separate closure pass) | certificate | `python3 cell_cover.py 61 400 12` | `CLOSED after 100 generations. cells=5596342, w-range=(-3.1725, 3.1725), u-range=(-5.435, 5.435)` | 17 s |
| `cell_cover.py` | Sharper bounds after Theorem B: \|u_n\| <= 1.695, 1.775, 2.615 for mu <= 0.01, 0.05, 0.1 | certificate | `python3 cell_cover.py M 200 10` for M = 2, 10, 20 | u-range 1.695, 1.775, 2.615 | 1 s each |
| `lattice_reach.py` | Remark after Theorem B: with inputs in (1/800)Z and \|x\| <= 61/400, the exact reachable set from 0 reaches \|u\| = 5.42125 (so the sup lies in [5.42125, 5.435]) | exhaustive exact search (lower bound) | `python3 lattice_reach.py 61 400 800` | `max \|u\| = 4337/800 = 5.42125` (22 251 722 states) | 3 min |
| `verify_escape.py` + `escape_4_25.txt` | Theorem D: the 617-input word (multiples of 1/100, \|x\| <= 4/25) drives 0 to (0, -5506/25); phi(220) > 0 checked without square roots | certificate (exact replay) | `python3 verify_escape.py escape_4_25.txt` | `final state (w,u) = 0 -5506/25 ... OK` | < 1 s |
| `escape_path.py` | Appendix (the escape word): how the word was found, by exact breadth-first search on (1/100)Z (291 inputs, to \|u\| >= 24) and then on (1/25)Z (326 inputs, to depth 220.24). Not part of the proof | search | `python3 escape_path.py 16 100 24 4 25 220 OUT` | OUT identical to `escape_4_25.txt` | 2 s |
| `ties.py` | After Theorem D: the 25 ties all have input -4/25; raising them by 1e-6 removes every tie and still ends at depth 220.2298... > 220; 1e-5, 1e-4, 1e-3 lose the escape | exact replay | `python3 ties.py` | `eta=1e-6: ... end = (2.5e-05, -220.229850); ... True` | < 1 s |
| `cell_cover3.py` | Theorem E: bounded orbits from 0 for (mu, delta) = (0.3, 0.05), (0.5, 0.04), (0.8, 0.02), with the bounds of its table | certificate | `python3 cell_cover3.py 30 5 100 8`; `25 2 50 20`; `40 1 50 24` | `CLOSED`; u-range 4.07, 5.14, 15.34; w-range 2.57, 2.68, 3.58; 6 987 472, 1 649 676, 6 120 396 cells | 12 s, 3 s, 7 s |
| `examples.py` | Worked examples: orbits from 0 (x = 1/2 and the 4-cycle at x = 0); the drift example; the two P_16 vertex images; word statistics of Theorem D (617 inputs, 25 ties, largest jump 8/25) and the continuation turning values 277.72, 304.64, 390.88, 471.92; pump example (263, 709, 1991; G(100) = 192.5; phi root 31.2); the pump orbit of the figure (8, -19, 29, -46, 48 steps); ramped pump (2863.2, 4160.8, 5985.4; G_T(2000) = 2613.1); 336 pi, 6 pi, 12.5 pi, 40 pi; 3/128; delta(1/2) = 1/672, T = 671, 452 937; mu = 0.8 example (23.25); corner start (3,1) | illustration (exact rationals) | `python3 examples.py` | the numbers listed | < 1 s |
| `thresholds.py` | Table of oversampling factors: Theorem A 230.8, 1055.6, 26389; Theorem E 18.85, 39.27, 125.7; JKL filter k = 3 as printed 379.7 and with the factor pi 1192.8 | arithmetic | `python3 thresholds.py` | the table | < 1 s |
| `yilmaz_gamma1.py` | Comparison with Yilmaz's theorem as restated by Bandklayder and Ward: gamma = 1 is admissible exactly for amplitude <= 1/9 (C = 10, gamma-range [1/8, 1]) | arithmetic + scan | `python3 yilmaz_gamma1.py` | `gamma range [ 1/8 , 1 ]`, `0.11111` | 2 s |

Hand proofs (Theorem A, the bandlimited corollary, the larger-slew proposition, Theorem C, the ramped pump) need no
code.

## nilsystems/

| Script | What it checks (note's numbering) | Kind | How to run | Expected output | Time |
|---|---|---|---|---|---|
| `chord_cert.py` (uses `cover_area.py`) | Definition "Certified region" and its table: for each listed interval J, a union of grid squares (side 1/400) with M_x(P_J) in P_J for all x in J (either bit on s = 0), P_J + (2Z)^2 = R^2, area < 8, (0,0) interior. Greedy: J_k = [(8k-8)/400, (8k+8)/400], k = 0..25, and [-1/20, 1/20]; Daubechies-DeVore: J_k = [(20k-20)/400, (20k+20)/400], k = 0..12, and [-1/10, 1/10]; mirror images by symmetry | certificate | `python3 chord_cert.py 1 1 192 208 400 7` (gamma = g1/g2, J = [m0/400, m1/400]) | `REGION CERTIFIED`; largest areas 7.7311 (greedy k = 25), 6.1915 ([-1/20, 1/20]), 7.9001 (DD k = 12), 7.2628 ([-1/10, 1/10]) | 1-2 s each |
| `chord_cert.py` | Section "What is not covered", rational constants: the chord condition holds for greedy k = 0..24 and [-1/20, 1/20], and for DD k = 0..12; it fails for greedy k = 25 (c = 1/2) and DD [-1/10, 1/10] | certificate | same runs | `chord condition ...: holds` / `FAILS` | same |
| `tables.py` | Introduction (the greedy orbit at constant input 1/2 from reset, exact: returns to (0,0) after 8 steps, bit mean 1/2); Example "The headline input" (input range, first five steps), Example "Torus coordinates along the headline orbit", Example "A chirp from reset", Example "A chirp with a third harmonic" (input range, \|w\| = 0.015 sqrt 3 = 0.025981); the Bessel bound 0.2 + 6.18/x <= 0.4472; 5 + pi^2/6 | illustration (mpmath, 40 digits) | `python3 tables.py` | the table entries to six decimals | 1 s |
| `merge_adv.py` | Example "Merge times, observed", first part: area 6.1915; reset state has 1 lift; 3000 random starts max 17 (mean 1.34); boundary starts and local search 18 | illustration (float) | `python3 merge_adv.py` | as stated | 5 s |
| `merge_hiarea.py` | Same example, second part: J = [184/400, 200/400], area 7.406; reset state has 2 lifts, merged within 3 steps over 300 phase pairs; max 40 over random and boundary starts | illustration (float) | `python3 merge_hiarea.py` | as stated | 7 s |
| `mobius_check.py` | Example "The headline input, continued": (1/N) sum mu(n) e_n = -1.17e-3 (N = 1e6), 1.1e-4 (N = 2e6); random-sign size 7.8e-4, 5.5e-4 | illustration (float) | `python3 mobius_check.py` | as stated | 3 s |
| `idle2.py` | Example "Idle tones, observed": tone 0.33/0.32/0.32 and 0.9997; chirp 0.07/0.013/<0.003 and 0.18/0.038/0.005 | illustration (float orbit, exact phases) | `python3 idle2.py` | as stated | 40 s |
| `moments.py` | Remark after the fourth-moment lemma: over about 1800 convergent denominators and a partial-quotient search with q <= 2500, the largest E\|Sigma_q\|^4/q^2 found is about 1.70; the count 2n^2 - n (degree >= 3); max of J_0 on [25, 5000] about 0.157 | illustration (float, seeded random search) | `python3 moments.py` | `instances 1805`, worst 1.68 (random) and 1.696 (hill-climb); counts 45, 561, 3160 = 2n^2 - n; `max J0 on [25,5000] 0.1567` | 20 s |

The rest of the nilsystems note (Theorems A, B, C, the chirp results) is proved by hand; the computer enters only
through the certified regions.

---

## Use of generative AI

The mathematics in both notes was proved by Claude agents (Anthropic), and this code was written by them, in a
research program designed and directed by the author, who is responsible for the content. The certificates were rerun, and for the
main certificates reproduced with independently written code, by further AI agents acting as referees. The
certificates are short integer-arithmetic programs, and anyone can rerun them here.

## Author

Jessica Liu, The CUNY Graduate Center.

## License

Apache License 2.0 (see `LICENSE`).
