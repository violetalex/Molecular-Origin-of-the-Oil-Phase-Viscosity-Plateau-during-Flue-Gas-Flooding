#!/bin/bash
# =====================================================================
# run_wallgas.sh —— §3.6 矿物表面 CO2/N2 吸附选择性批次
# 石英/方解石 × 2 种子，4 线程/seed 并行；冒烟用 arg=smoke。
# 输出: {qtz,cal}_F15/{r1,r2}_gas.dump + logs/r*.done
# =====================================================================
LMP=/home/hajimi/miniconda3/envs/lammps/bin/lmp
export OMP_NUM_THREADS=4
ROOT=/home/hajimi/lammps_projects/guozhong_3phase
cd "$ROOT/cases/phase4_wallgas"

if [ "$1" = "smoke" ]; then
    cd qtz_F15
    echo "=== 冒烟 $(date +%F_%T) ==="
    $LMP -in ../phase4_wallgas.in -var prefix smoke -var seed 1001 \
        -var nvt_steps 100 -var nsteps 100 -log log_smoke.lammps
    echo "exit=$?"; ls -la smoke_gas.dump 2>&1; exit 0
fi

run_one() {
    d=$1; rep=$2; seed=$3
    cd "$ROOT/cases/phase4_wallgas/$d"
    mkdir -p logs
    if [ -f "logs/${rep}.done" ]; then echo "[skip] $d/$rep"; return; fi
    echo "[run] $d/$rep seed=$seed $(date +%F_%T)"
    $LMP -in ../phase4_wallgas.in -var prefix "$rep" -var seed "$seed" \
        -var nvt_steps 500000 -var nsteps 1000000 \
        -log "log_${rep}.lammps" > "logs/${rep}.out" 2>&1
    if [ $? -eq 0 ]; then touch "logs/${rep}.done"; echo "[done] $d/$rep $(date +%F_%T)"
    else echo "[FAIL] $d/$rep 见 logs/${rep}.out"; fi
}

run_one qtz_F15 r1 1001 &
run_one cal_F15 r1 1001 &
run_one qtz_F15 r2 2002 &
run_one cal_F15 r2 2002 &
wait
echo "=== WALLGAS_ALL_DONE $(date +%F_%T) ==="
