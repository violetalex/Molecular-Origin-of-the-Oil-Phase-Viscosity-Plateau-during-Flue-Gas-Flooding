#!/bin/bash
# run_high.sh —— 高 CO2 档位长 Green-Kubo 批次
#   x_CO2 = 1.0/1.5/2.0/3.0 × 3 种子(1001/2002/3003)，生产 10 ns（收敛加强）
#   NPT 加长到 1 ns（大盒高 CO2 密度标定更充分）
# 用法: bash cases/phase2_visc/run_high.sh [NPROC]
# 日志: cases/phase2_visc/logs_high/ ; GK: <x>_<rep>.gk{1,2}.dat
LMP=/home/hajimi/miniconda3/envs/lammps/bin/lmp
NPROC=${1:-4}
export OMP_NUM_THREADS=4

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
cd "$ROOT/cases/phase2_visc"
mkdir -p logs_high
echo "=== Phase2-high GK 批次 $(date +%F_%T) NPROC=$NPROC ==="

run_one() {
    x=$1; seed=$2; rep=$3
    if [ -f "logs_high/${x}_${rep}.done" ]; then
        echo "[skip] ${x}_${rep} 已存在"; return
    fi
    $LMP -in in.gk -log "logs_high/log_${x}_${rep}.lammps" \
        -var data_file "data_${x}_${rep}.bulk" -var prefix "${x}_${rep}" -var seed "$seed" \
        -var has_charge 1 -var npt_steps 500000 -var prod_steps 5000000 \
        > "logs_high/${x}_${rep}.out" 2>&1
    if [ $? -eq 0 ]; then
        touch "logs_high/${x}_${rep}.done"
        echo "[done] ${x}_${rep} $(date +%F_%T)"
    else
        echo "[FAIL] ${x}_${rep} $(date +%F_%T) 见 logs_high/${x}_${rep}.out"
    fi
}

JOBS=()
for seed in 1001 2002 3003; do
    case $seed in 1001) rep=r1;; 2002) rep=r2;; 3003) rep=r3;; esac
    for x in x10 x15 x20 x30; do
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
echo "=== HIGH ALL DONE $(date +%F_%T) ==="
