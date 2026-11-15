
# ============================================================
#   chmod +x run_high.sh
#   nohup ./run_high.sh > run_high.out 2>&1 &
# ============================================================

set -u

mkdir -p logs

echo "============================================"
echo "Start: $(date)"
echo "Working dir: $(pwd)"
echo "============================================"

for n in 40 150 450; do
  rel="high"
  log="logs/n${n}_${rel}.log"
  echo "[launch] n=${n}, rel=${rel}  ->  ${log}"
  Rscript -e "source('Simulation.R'); run.sim(n=${n}, rel='${rel}', reps=1:500)" \
    > "${log}" 2>&1 &
done

echo "--------------------------------------------"
echo "All 3 processes launched. Waiting..."
echo "--------------------------------------------"
wait

echo "============================================"
echo "All done: $(date)"
echo "Results:"
ls -lh n*high-res.rds 2>/dev/null || true
echo "============================================"