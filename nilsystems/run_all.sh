#!/bin/sh
# Reruns every computation behind the note "nilsystems" from this folder.  Python 3 with numpy, scipy and mpmath.
# Default: the exact certificates and the worked examples (about 1.5 minutes).  ./run_all.sh full  adds the
# floating-point illustrations (merge times, Mobius sums, idle tones, fourth moments; about 3 more minutes).
cd "$(dirname "$0")"
echo "== Certified regions, greedy rule (gamma = 1): J_k = [(8k-8)/400, (8k+8)/400], k = 0..25, and [-20/400, 20/400] =="
k=0; while [ $k -le 25 ]; do c=$((8*k)); python3 chord_cert.py 1 1 $((c-8)) $((c+8)) 400 7; k=$((k+1)); done
python3 chord_cert.py 1 1 -20 20 400 7
echo "== Certified regions, Daubechies-DeVore rule (gamma = 1/2): J_k = [(20k-20)/400, (20k+20)/400], k = 0..12, and [-40/400, 40/400] =="
k=0; while [ $k -le 12 ]; do c=$((20*k)); python3 chord_cert.py 1 2 $((c-20)) $((c+20)) 400 7; k=$((k+1)); done
python3 chord_cert.py 1 2 -40 40 400 7
echo "== Worked examples (headline input, torus coordinates, chirp), Bessel bound =="
python3 tables.py
if [ "$1" = "full" ]; then
  echo "== Merge times, observed (region for [-1/20, 1/20]) =="
  python3 merge_adv.py
  echo "== Merge times, observed (region for [184/400, 200/400]) =="
  python3 merge_hiarea.py
  echo "== Mobius sums along the headline orbit =="
  python3 mobius_check.py
  echo "== Idle tones, observed =="
  python3 idle2.py
  echo "== Fourth moments of the Weyl sums; 2n^2 - n count; max J_0 on [25, 5000] =="
  python3 moments.py
fi
