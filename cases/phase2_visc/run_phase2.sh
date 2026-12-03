#!/bin/bash
# =====================================================================
# run_phase2.sh —— Phase 2 黏度-浓度律 μ(x_CO2) 快速批次（Green-Kubo）
# 5 点 × 2 种子 = 10 job，NPROC 路并行；每 job 约 17 min（n_oil=200, 4 线程）。
# 用法（WSL 内）:
#   bash cases/phase2_visc/run_phase2.sh [NPROC]
# 日志: cases/phase2_visc/log_<x>_<rep>.lammps ；GK 相关文件 <x>_<rep>.gk{1,2}.dat
# 生产体积 V 在 log 末尾 thermo 'vol' 列（后处理用 post/gk_analyze.py）。
# =====================================================================
LMP=/home/hajimi/miniconda3/envs/lammps/bin/lmp
NPROC=${1:-4}
export OMP_NUM_THREADS=4

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
cd "$ROOT/cases/phase2_visc"
mkdir -p logs
echo "=== Phase2 GK 批次 $(date +%F_%T) NPROC=$NPROC ==="

run_one() {
    x=$1; seed=$2; rep=$3
    if [ -f "logs/${x}_${rep}.done" ]; then
        echo "[skip] ${x}_${rep} 已存在"
        return
    fi
    hc=1
    [ "$x" = "x00" ] && hc=0
    $LMP -in in.gk -log "logs/log_${x}_${rep}.lammps" \
        -var data_file "data_${x}_${rep}.bulk" -var prefix "${x}_${rep}" -var seed "$seed" \
        -var has_charge "$hc" \
        > "logs/${x}_${rep}.out" 2>&1
    if [ $? -eq 0 ]; then
        touch "logs/${x}_${rep}.done"
        echo "[done] ${x}_${rep} $(date +%F_%T)"
    else
        echo "[FAIL] ${x}_${rep} $(date +%F_%T) 见 logs/${x}_${rep}.out"
    fi
}

# ---- 构建 job 列表 ----
JOBS=()
for seed in 1001 2002; do
    [ "$seed" = "1001" ] && rep=r1 || rep=r2
    for x in x00 x02 x04 x06 x08; do
        JOBS+=("$x $seed $rep")
    done
done

# ---- NPROC 路并行（分批） ----
count=0
for j in "${JOBS[@]}"; do
    run_one $j &
    count=$((count+1))
    if [ $((count % NPROC)) -eq 0 ]; then
        wait
    fi
done
wait

echo "=== ALL DONE $(date +%F_%T) ==="
echo "生产体积 V（每 job 取 log 末尾 vol 列）:"
for j in "${JOBS[@]}"; do
    set -- $j
    x=$1; rep=$3
    V=$(grep -E '^\s*[0-9]+\s' "logs/log_${x}_${rep}.lammps" | tail -1 | awk '{print $7}')
    echo "  ${x}_${rep}  V=${V} A^3"
done
