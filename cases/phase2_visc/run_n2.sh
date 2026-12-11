#!/bin/bash
# run_n2.sh —— 油+N2 Green-Kubo 批次（N2 减黏效应检查，审稿人2第3点）
#   x_N2 = 0.2 / 0.4 × 2 种子(1001/2002)，生产 5 ns（dt=1 fs）
# 用法: bash cases/phase2_visc/run_n2.sh [NPROC]
LMP=/home/hajimi/miniconda3/envs/lammps/bin/lmp
NPROC=${1:-2}
export OMP_NUM_THREADS=4

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
cd "$ROOT/cases/phase2_visc"
mkdir -p logs_n2
echo "=== N2-oil GK 批次 $(date +%F_%T) NPROC=$NPROC ==="

run_one() {
    x=$1; seed=$2; rep=$3
    if [ -f "logs_n2/${x}_${rep}.done" ]; then
        echo "[skip] ${x}_${rep} 已存在"; return
    fi
    $LMP -in in.gk_n2 -log "logs_n2/log_${x}_${rep}.lammps" \
        -var data_file "data_${x}_${rep}.bulk" -var prefix "${x}_${rep}" -var seed "$seed" \
        -var has_charge 1 \
        > "logs_n2/${x}_${rep}.out" 2>&1
    if [ $? -eq 0 ]; then
        touch "logs_n2/${x}_${rep}.done"
        echo "[done] ${x}_${rep} $(date +%F_%T)"
    else
        echo "[FAIL] ${x}_${rep} $(date +%F_%T) 见 logs_n2/${x}_${rep}.out"
    fi
}

JOBS=()
for seed in 1001 2002; do
    case $seed in 1001) rep=r1;; 2002) rep=r2;; esac
    for x in n02 n04; do
        JOBS+=("$x $seed $rep")
    done
done

count=0
for j in "${JOBS[@]}"; do
    run_one $j &
    count=$((count+1))
    if [ $((count % NPROC)) -eq 0 ]; then wait; fi
done
wait
echo "=== N2 ALL DONE $(date +%F_%T) ==="
