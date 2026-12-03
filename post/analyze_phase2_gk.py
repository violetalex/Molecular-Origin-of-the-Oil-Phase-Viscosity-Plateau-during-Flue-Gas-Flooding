#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_phase2_gk.py —— Phase 2 Green-Kubo 黏度-浓度律 μ(x_CO2) 后处理。

输入：cases/phase2_visc/ 下各 job 的 <x>_<rep>.gk2.dat（长窗口 100 ps）与
logs/log_<x>_<rep>.lammps（取 NVE 生产段的实际体积 V 与平均温度 T）。
口径：
  η = (V/k_BT) ∫<P_αβ(0)P_αβ(t)>dt（5 分量平均，位力部分，见 gk_analyze.py）
  x_CO2 = 每油分子 CO2 数（与 Phase 1 一致）
  相对量 = μ(x_CO2)/μ(x_CO2=0)，x00 点在本批次内自洽重算（非 NEMD 绝对值）。

据实原则：只算不编；平台判读输出多个时刻 η(t) 供人工核对，不做隐性外推。

用法（WSL 内，项目根）:
  python post/analyze_phase2_gk.py [--t-plateau 50]
"""
import argparse
import os
import sys
import math

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gk_analyze as G

CASES = [("x00", 0.0), ("x02", 0.2), ("x04", 0.4), ("x06", 0.6), ("x08", 0.8)]
REPS = ["r1", "r2"]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASE_DIR = os.path.join(ROOT, "cases", "phase2_visc")

# 单位校正（据实）：gk_analyze 的 running_integral 把 ave/correlate 的 TimeDelta
# 列当 fs 用（Phase 0 死油 dt_prod=1.0 fs 时成立）。Phase 2 生产 timestep=2.0 fs，
# TimeDelta 是 timestep 单位，故须 ×DT_PROD 转成 fs，否则 η 与平台窗口索引均差 2×。
DT_PROD = 2.0


def extract_V_T(logpath):
    """从 NVE 生产段 log 提取平均温度 T 与体积 V（列: step temp press vol lx ly lz ...）。

    NVE 段特征：thermo_style 含 c_pv[4]（剪切/GK 特有）。取含该列的行。
    """
    Ts, Vs = [], []
    for ln in open(logpath, encoding="utf-8", errors="replace"):
        tok = ln.split()
        if len(tok) < 8:
            continue
        try:
            vals = [float(x) for x in tok]
        except ValueError:
            continue
        if len(vals) >= 7:
            Ts.append(vals[1])
            Vs.append(vals[3])   # vol
    if not Ts:
        raise ValueError(f"{logpath}: 未解析到 NVE 生产段")
    return sum(Ts) / len(Ts), sum(Vs) / len(Vs)


def plateau_eta(files, V, T, t_lo=30.0, t_hi=60.0):
    """多副本按 Ncount 加权合并 → η(t)，在 [t_lo, t_hi] ps 平台区取中位数。"""
    parsed = [G.parse_gk(p) for p in files]
    td, nc, C = G.combine(parsed)
    # TimeDelta 列是 timestep 单位 → ×DT_PROD 转 fs（见文件头注释）
    td = [t * DT_PROD for t in td]
    Cm = [sum(C[k][j] for k in range(5)) / 5.0 for j in range(len(td))]
    S, dt = G.running_integral(td, Cm)
    fac = G.eta_pas(V, T)
    # 平台区（ps → 索引）
    j_lo = int(round(t_lo * 1000 / dt))
    j_hi = int(round(t_hi * 1000 / dt))
    j_lo = max(0, min(j_lo, len(S) - 1))
    j_hi = max(0, min(j_hi, len(S) - 1))
    if j_hi <= j_lo:
        j_lo, j_hi = 0, len(S) - 1
    plat = sorted(fac * S[j] for j in range(j_lo, j_hi + 1))
    eta = plat[len(plat) // 2] * 1000.0   # mPa·s
    # 也报告平台区首末/均值供核对
    eta_start = fac * S[j_lo] * 1000.0
    eta_end = fac * S[j_hi] * 1000.0
    return eta, eta_start, eta_end, td, S, fac


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--t-plateau", type=float, default=None,
                    help="覆盖平台区中点 ps（默认 30–60 ps 中位数）")
    args = ap.parse_args()

    print("=" * 78)
    print("Phase 2 GK 黏度-浓度律（5 分量平均，位力部分）")
    print("=" * 78)
    rows = {}
    for name, xv in CASES:
        files, Ts, Vs = [], [], []
        for rep in REPS:
            gk = os.path.join(CASE_DIR, f"{name}_{rep}.gk2.dat")
            lg = os.path.join(CASE_DIR, "logs", f"log_{name}_{rep}.lammps")
            dn = os.path.join(CASE_DIR, "logs", f"{name}_{rep}.done")
            # .done 是完成标志；ave/correlate 在 NVE 生产过程中会增量写出 gk2.dat，
            # 仅凭文件存在会误把“仍在运行的部分快照”当完整结果 → 必须同时要求 .done。
            if not os.path.exists(gk) or not os.path.exists(lg) or not os.path.exists(dn):
                print(f"[缺] {name}_{rep} 未完成(gk2/log/done 不全)，跳过")
                continue
            T, V = extract_V_T(lg)
            files.append(gk); Ts.append(T); Vs.append(V)
        if not files:
            continue
        V = sum(Vs) / len(Vs)
        T = sum(Ts) / len(Ts)
        eta, e0, e1, td, S, fac = plateau_eta(files, V, T)
        rows[name] = (xv, eta, V, T, len(files))
        print(f"  x_CO2={xv:.1f}  n_rep={len(files)}  V={V:.0f} A^3  T={T:.1f} K  "
              f"η(平台[{30}-{60}ps])={eta:.3f} mPa·s  (η30={e0:.3f} η60={e1:.3f})")

    # 相对量
    if "x00" in rows:
        mu0 = rows["x00"][1]
        print("\n  相对黏度 μ/μ(x00):")
        for name, (xv, eta, V, T, n) in rows.items():
            print(f"    x_CO2={xv:.1f}  μ/μ0 = {eta/mu0:.4f}")
    else:
        print("\n  [注意] x00 缺失，无法算相对量")

    # 输出 CSV
    csv = os.path.join(CASE_DIR, "phase2_gk_summary.csv")
    with open(csv, "w") as f:
        f.write("case,x_CO2,eta_mPas,V_A3,T_K,n_rep\n")
        for name, (xv, eta, V, T, n) in rows.items():
            f.write(f"{name},{xv:.2f},{eta:.4f},{V:.1f},{T:.1f},{n}\n")
    print(f"\n  [write] {csv}")


if __name__ == "__main__":
    main()
