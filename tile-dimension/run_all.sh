#!/bin/sh
# Reruns the computations behind the note "tile dimension" (boundaries of invariant sets of piecewise affine lattice
# maps) from this folder.  Python 3, standard library only.  All arithmetic is exact (fractions, Q(sqrt D)).
# Default: every certificate and check that a proof or a worked example relies on (about 1 hour on one core;
#          the zone-M certificate alone takes about 30 minutes).
# ./run_all.sh full  adds the exact checks of the comb law on 32 fibres, the figure data, the persistence and
#          fan-count tests, and the scans behind the observations (about 1 more hour).
cd "$(dirname "$0")"
echo "== Example (second order, exact computations): invariant polygons, gamma = 1 and gamma = 1/2 =="
python3 polygon_cover.py 1 3 400 "1/2,-1/10" "1/10,1/10" "0,1/5"
python3 polygon_cover.py 1/2 3 400 "3/5,-1/5"
echo "== Theorem A in dimension one: 2000 random maps (cap 400, then cap 3000) =="
python3 test_1d_cover.py 2000 1
python3 test_1d_longrun.py
echo "== Absorption lemma (Appendix A): inequalities along random exact orbits =="
python3 absorb_check.py 1/2 4/5 0 1/5
python3 absorb_check.py 1 0 1/7 -1/2
python3 absorb_check2.py
echo "== Section 7: box containing K (sanity check), outer approximation, multiplicity table, tube table =="
python3 boxtest.py
python3 outer.py 1/10 5000 | grep "fixed"
python3 outer.py 0 5000 | grep "fixed"
python3 structX.py
python3 tube.py
echo "== Section 7: zone A certificate =="
python3 certA.py 19/200 21/200 600 | tail -1
echo "== Section 7: zone Z certificate and the satellite gap =="
python3 certZero.py -1/200 1/200 700 | tail -1
python3 satgap.py
echo "== Section 7: zone M certificate (36 chunks) =="
python3 certM.py 1/200 19/200 1/200 2000
python3 certM.py 21/200 39/200 1/200 2000
echo "== Section 7: cross-checks of the parametric engine against single-fibre computations =="
python3 r13fast.py 9/100 19/200 | tail -1
python3 r13fast.py 21/200 11/100 | tail -1
python3 r13fast.py 3/20 31/200 | tail -1
python3 r13fast.py 1/200 1/100 | tail -1
python3 r13zero.py | tail -1
python3 r13param.py 19/200 21/200 600 | tail -1
if [ "$1" = "full" ]; then
  echo "== Theorem 'the fan': comb law on 32 exact fibres (seeds and fields as in out_rational/checkcomb.out) =="
  python3 checkcomb.py 2 2 10
  python3 checkcomb.py 3 3 8
  python3 checkcomb.py 4 5 8
  python3 checkcomb.py 7 7 6
  echo "== Figure 1 data (TikZ to fan.tikz; agreement with the comb law on stderr) =="
  python3 fan_figure.py > fan.tikz
  echo "== Section 8: persistence step of Theorem C =="
  python3 persist_check.py
  echo "== Observation (edges piling up over a rational line) =="
  python3 fibre_fan.py 1/10
  python3 fibre_fan.py 1/20
  echo "== Observation (which fibres carry fans): gamma = 1/2, x = 4/5, and the standard rule gamma = 1 =="
  python3 fanscan.py 4/5 1/2 30
  for a in "1/10 1/200" "1/10 1/400" "0 1/200" "0 -1/200" "0 1/800" "0 -1/800"; do python3 comb.py $a 8 30 | tail -1; done
  python3 idscan.py 1 0,1/2,-1/2,1/3,2/3,-1/3,1/4,3/4,1/5,2/5,3/5
fi
