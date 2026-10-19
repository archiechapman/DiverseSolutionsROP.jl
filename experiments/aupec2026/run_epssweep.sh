#!/bin/sh
# 6 d values x 2 eps, 6 concurrent.
for eps in 0.01 0.02; do
  for d in 60 70 80 100 120 150; do
    bp=$(python -c "print(round($eps*10000))")
    if [ -f "results/epssweep118_d${d}_e${bp}_summary.csv" ]; then continue; fi
    while [ "$(jobs -p | wc -l)" -ge 6 ]; do wait -n; done
    julia --project=. epssweep118.jl "$d" "$eps" \
        > "epssweep_d${d}_e${bp}.log" 2> "epssweep_d${d}_e${bp}.err.log" &
  done
done
wait
echo "ALL EPSSWEEP RUNS COMPLETE"
