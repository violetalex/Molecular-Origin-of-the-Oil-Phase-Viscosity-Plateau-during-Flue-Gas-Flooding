#!/usr/bin/env bash
# =====================================================================
# run_all.sh <case> [rep] —— Phase 1 生产封装（3 重复循环）
# 协议: phase1_protocol.md §9 步骤 4（v1 定稿 2026-10-24）
# 本工作流不调用本脚本（只冒烟）；供后续工作流/用户在确认环境空闲后执行
# 用法（在案例目录内）:
#   cd cases/gas_CO2_15 && bash ../phase1_gas_oil/run_all.sh gas_CO2_15
#   cd cases/gas_CO2_15 && bash ../phase1_gas_oil/run_all.sh gas_CO2_15 2   # 仅第 2 重复
# 环境: 自动激活 conda env lammps；OMP_NUM_THREADS 默认 4（env 可覆盖）；
#   NSTEPS 默认 16000000（env 可覆盖）
# 安全: 执行前必须按协议 §9 步骤 0 人工 ps aux 检查（本脚本不做强制杀进程，
#   只做只读提示；绝不干扰其他 lmp/mdns 任务）
# =====================================================================
set -euo pipefail

CASE=${1:?用法: run_all.sh <case> [rep]}
REP=${2:-all}

CONDA_BASE="${CONDA_BASE:-$HOME/miniconda3}"
if [ ! -f "$CONDA_BASE/etc/profile.d/conda.sh" ]; then
  CONDA_BASE="$HOME/anaconda3"
fi
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate lammps
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"

if pgrep -f 'lmp_.*|lmp -in' >/dev/null 2>&1; then
  echo "[run_all] 提示: 检测到疑似 lmp 进程（见上）——按协议 §9 步骤 0 请人工确认无冲突后再跑" >&2
fi

NSTEPS=${NSTEPS:-16000000}
SEEDS=(1001 2002 3003)

run_rep() {
  local i=$1
  local seed=${SEEDS[$((i-1))]}
  echo "[run_all] case=$CASE rep=$i seed=$seed nsteps=$NSTEPS start=$(date +%H:%M:%S)"
  lmp -in ../phase1_gas_oil/in.equil \
      -var data_file data.gas_oil \
      -var seed "$seed" \
      -var prefix "${CASE}_r${i}" \
      -var prof_prefix "${CASE}_r${i}" \
      -var nsteps "$NSTEPS" \
      -log "log_r${i}.lammps"
  echo "[run_all] case=$CASE rep=$i done=$(date +%H:%M:%S)"
}

if [ "$REP" = "all" ]; then
  for i in 1 2 3; do run_rep "$i"; done
else
  run_rep "$REP"
fi
echo "[run_all] done case=$CASE"
