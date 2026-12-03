#!/bin/bash
# =====================================================================
# run_bulkwater.sh —— §3.5 bulk 水+CO2 MSD 扩散系数批次
# 3 种子 × 2 ns NVE 生产，4 线程/seed 并行；冒烟用 arg=smoke。
# 用法（WSL 内）:
#   bash cases/phase3_waterfilm/run_bulkwater.sh smoke   # 冒烟(~几十秒)
#   bash cases/phase3_waterfilm/run_bulkwater.sh          # 生产 3 seed
# 输出: bulk/{r1,r2,r3}_msd.dat + *.restart + *_final.data + logs/r*.done
# =====================================================================
LMP=/home/hajimi/miniconda3/envs/lammps/bin/lmp
export OMP_NUM_THREADS=4

ROOT=/home/hajimi/lammps_projects/guozhong_3phase
cd "$ROOT/cases/phase3_waterfilm"
mkdir -p bulk/logs

if [ "$1" = "smoke" ]; then
    echo "=== 冒烟 $(date +%F_%T) ==="
    $LMP -in phase3_bulkwater.in -var prefix bulk/smoke -var seed 1001 \
        -var nvt_steps 100 -var nsteps 100 -log bulk/log_smoke.lammps
    echo "exit=$?"
    ls -la bulk/smoke_msd.dat 2>&1
    exit 0
fi

run_one() {
    seed=$1; rep=$2
    if [ -f "bulk/logs/${rep}.done" ]; then
        echo "[skip] ${rep} 已存在"
        return
    fi
    echo "[run] ${rep} seed=${seed} $(date +%F_%T)"
    $LMP -in phase3_bulkwater.in -var prefix "bulk/${rep}" -var seed "$seed" \
        -var nvt_steps 500000 -var nsteps 2000000 \
        -log "bulk/log_${rep}.lammps" > "bulk/logs/${rep}.out" 2>&1
    if [ $? -eq 0 ]; then
        touch "bulk/logs/${rep}.done"
        echo "[done] ${rep} $(date +%F_%T)"
    else
        echo "[FAIL] ${rep} $(date +%F_%T) 见 bulk/logs/${rep}.out"
    fi
}

run_one 1001 r1 &
run_one 2002 r2 &
run_one 3003 r3 &
wait

echo "=== BULKWATER_ALL_DONE $(date +%F_%T) ==="
ls -la bulk/*_msd.dat 2>&1
