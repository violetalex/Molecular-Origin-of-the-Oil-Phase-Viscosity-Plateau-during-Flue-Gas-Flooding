#!/bin/bash
# =====================================================================
# run_final.sh —— 死油黏度终局基准批次（同盒: 3ns 收敛盒 Lxy=41.5770 A, rho≈0.7239）
# 全部剪切 run 读同一 dead_oil_npt.data（in.shear 默认 ${data_file}=dead_oil_npt.data，不改）。
# 顺序执行（不并行），每档 echo 进度。
# 参数按终局任务给定（诊断代理未提供 run_instructions 修正参数，故完全采用任务参数）:
#   1e9 ×2 (seed 3011/3012, 1000000 步) / 3e9 ×4 (seed 3011-3014, 700000 步 = 1.4 ns 加倍采样)
#   / 1e10 ×2 (seed 3011/3012, 100000 步)。种子与既有 3001-3004 不撞。
# 1e11 禁用（nvt/sllod 极高率恒温器失真）。
# 日志: logs/final/dead_oil.shear_*.log（相对本目录 cases/dead_oil_visc/）; 汇总输出 run_final.out
# 墙钟预估(4线程): 36×2 + 26×4 + 4.3×2 ≈ 185 min
# 用法: conda activate lammps 后  bash cases/dead_oil_visc/run_final.sh
# =====================================================================
set -e
NT=4
export OMP_NUM_THREADS=$NT
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
cd "$ROOT/cases/dead_oil_visc"
mkdir -p logs/final

echo "=== [1/8] $(date +%F_%T) shear srate=1e9 rep=5 seed=3011 steps=1000000 ==="
lmp -in in.shear -var omp_threads $NT -var srate 1e9 -var nsteps 1000000 \
    -var seed 3011 -var prefix dead_oil_1e9_r5 \
    -log logs/final/dead_oil.shear_1e9_r5.log

echo "=== [2/8] $(date +%F_%T) shear srate=1e9 rep=6 seed=3012 steps=1000000 ==="
lmp -in in.shear -var omp_threads $NT -var srate 1e9 -var nsteps 1000000 \
    -var seed 3012 -var prefix dead_oil_1e9_r6 \
    -log logs/final/dead_oil.shear_1e9_r6.log

echo "=== [3/8] $(date +%F_%T) shear srate=3e9 rep=5 seed=3011 steps=700000 ==="
lmp -in in.shear -var omp_threads $NT -var srate 3e9 -var nsteps 700000 \
    -var seed 3011 -var prefix dead_oil_3e9_r5 \
    -log logs/final/dead_oil.shear_3e9_r5.log

echo "=== [4/8] $(date +%F_%T) shear srate=3e9 rep=6 seed=3012 steps=700000 ==="
lmp -in in.shear -var omp_threads $NT -var srate 3e9 -var nsteps 700000 \
    -var seed 3012 -var prefix dead_oil_3e9_r6 \
    -log logs/final/dead_oil.shear_3e9_r6.log

echo "=== [5/8] $(date +%F_%T) shear srate=3e9 rep=7 seed=3013 steps=700000 ==="
lmp -in in.shear -var omp_threads $NT -var srate 3e9 -var nsteps 700000 \
    -var seed 3013 -var prefix dead_oil_3e9_r7 \
    -log logs/final/dead_oil.shear_3e9_r7.log

echo "=== [6/8] $(date +%F_%T) shear srate=3e9 rep=8 seed=3014 steps=700000 ==="
lmp -in in.shear -var omp_threads $NT -var srate 3e9 -var nsteps 700000 \
    -var seed 3014 -var prefix dead_oil_3e9_r8 \
    -log logs/final/dead_oil.shear_3e9_r8.log

echo "=== [7/8] $(date +%F_%T) shear srate=1e10 rep=5 seed=3011 steps=100000 ==="
lmp -in in.shear -var omp_threads $NT -var srate 1e10 -var nsteps 100000 \
    -var seed 3011 -var prefix dead_oil_1e10_r5 \
    -log logs/final/dead_oil.shear_1e10_r5.log

echo "=== [8/8] $(date +%F_%T) shear srate=1e10 rep=6 seed=3012 steps=100000 ==="
lmp -in in.shear -var omp_threads $NT -var srate 1e10 -var nsteps 100000 \
    -var seed 3012 -var prefix dead_oil_1e10_r6 \
    -log logs/final/dead_oil.shear_1e10_r6.log

echo "=== ALL DONE $(date +%F_%T) ==="
