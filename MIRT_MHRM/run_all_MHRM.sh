#!/bin/bash
cd "$(dirname "$0")"
mkdir -p logs results

for n in 1000 500 200 100; do
  for blk in $(seq 0 9); do
    r1=$(( blk * 50 + 1 ))
    r2=$(( blk * 50 + 50 ))
    Rscript run_chunk_MHRM.R $n $r1 $r2 results/n${n}_${r1}_${r2}.rds \
      > logs/n${n}_${r1}.log 2>&1 &
  done
done

wait
echo done
