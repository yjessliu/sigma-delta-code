#!/bin/sh
# Reruns every computation behind the note "varying inputs" from this folder.  Python 3 with numpy.
# Default: everything except the lattice search (about 1 minute; Theorem E's first row needs about 2.5 GB of RAM).
# ./run_all.sh full  adds the exhaustive 1/800 lattice search (about 3 minutes and 3.6 GB of RAM).
cd "$(dirname "$0")"
echo "== Proposition (P_16): invariant 16-gon for amplitude 2/25 =="
python3 verify_invariant.py 2/25 "-62/25,-1 -39/25,-64/25 -16/25,-16/5 7/25,-73/25 11/25,-69/25 34/25,-39/25 38/25,-31/25 61/25,22/25 62/25,1 39/25,64/25 16/25,16/5 -7/25,73/25 -11/25,69/25 -34/25,39/25 -38/25,31/25 -61/25,-22/25"
echo "== Theorem B: grid-cell invariant set, mu = 61/400 =="
python3 cell_cover.py 61 400 12 | grep -v "  gen"
echo "== After Theorem B: sharper bounds at mu = 0.01, 0.05, 0.1 =="
for m in 2 10 20; do python3 cell_cover.py $m 200 10 | grep -v "  gen"; done
echo "== Theorem D: the 617-input escape word, mu = 4/25 =="
python3 verify_escape.py escape_4_25.txt
echo "== Appendix: rerun the search that found the word (must reproduce escape_4_25.txt) =="
python3 escape_path.py 16 100 24 4 25 220 escape_search_out.txt && cmp escape_search_out.txt escape_4_25.txt && echo "OK: search output identical to escape_4_25.txt"
rm -f escape_search_out.txt
echo "== After Theorem D: removing the ties =="
python3 ties.py
echo "== Worked examples =="
python3 examples.py
echo "== Table: oversampling thresholds =="
python3 thresholds.py
echo "== Comparison with Yilmaz's theorem (gamma = 1) =="
python3 yilmaz_gamma1.py
echo "== Theorem E: (mu, delta) = (0.3, 0.05), mesh 1/100 =="
python3 cell_cover3.py 30 5 100 8
echo "== Theorem E: (mu, delta) = (0.5, 0.04), mesh 1/50 =="
python3 cell_cover3.py 25 2 50 20
echo "== Theorem E: (mu, delta) = (0.8, 0.02), mesh 1/50 =="
python3 cell_cover3.py 40 1 50 24
if [ "$1" = "full" ]; then
  echo "== After Theorem B: exhaustive search over inputs in (1/800)Z, mu = 61/400 =="
  python3 lattice_reach.py 61 400 800
fi
