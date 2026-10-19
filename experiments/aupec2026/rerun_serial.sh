#!/bin/sh
# Re-run the contended timeouts with 2 concurrent and a 3 h per-solve cap.
# d=60 is deliberately excluded: at eps=2% it already hit the K=30 budget and at
# eps=1% it reached 28 in 7 h, so that row stays K-censored however long we run.
for c in "80 0.01" "80 0.02" "70 0.01" "70 0.02"; do
  set -- $c
  d=$1; eps=$2
  bp=$(python -c "print(round($eps*10000))")
  while [ "$(jobs -p | wc -l)" -ge 2 ]; do wait -n; done
  julia --project=. epssweep118.jl "$d" "$eps" 10800 \
      > "epssweep_d${d}_e${bp}_rerun.log" 2> "epssweep_d${d}_e${bp}_rerun.err.log" &
done
wait
echo "ALL RERUNS COMPLETE"
