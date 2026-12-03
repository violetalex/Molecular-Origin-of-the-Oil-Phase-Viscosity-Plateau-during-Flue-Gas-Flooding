#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_phase3_selfenrich.py —— §3.4 惰性自富集与传质自限制(M2)分析

读各案例 recenter_solubility.py 产出的 <case>_<seed>_recenter.tsv，取末窗
（末 4 ns = 80 帧，每 50 ps 一帧）平均，量化 M2 惰性自富集：

  (1) 闭盒耗竭  Δy_CO2 = y_CO2_init − y_CO2_free（CO2 优先溶入油 → 气相 CO2 下降）
  (2) N2 富集   气相 N2 分数 y_N2 从 (1−y_init) 上升到 (1−y_free)
  (3) 溶解占比  n_diss_CO2 / n_CO2_init（初始气相 CO2 有多少被油相抽走）
  (4) 选择性    K_sel = (x_CO2/x_N2)_oil ÷ (y_CO2/y_N2)_gas（与 Table 1 核对）

口径（据实，见记忆）：高 CO2 档(30/50/100)溶解弛豫 >16 ns，全程平均会被早期
瞬态污染（偏置 ~15%），故一律用末窗平均 + 报告全程对照。低 CO2 档不受影响。

纯标准库（无 numpy）。输入在 WSL 侧 ~/lammps_projects/guozhong_3phase/logs/phase1/。
"""
import os
import sys
import math

# (case, y_co2_init, n_co2_init, n_n2_init, [seeds])
CASES = [
    ("gas_N2",      0.00,   0, 547, ["r1", "r2", "r3"]),
    ("gas_CO2_15",  0.15,  82, 465, ["r1", "r2", "r3"]),
    ("gas_CO2_30",  0.30, 164, 383, ["r1", "r2", "r3"]),
    ("gas_CO2_50",  0.50, 274, 273, ["r1", "r3"]),
    ("gas_CO2_100", 1.00, 547,   0, ["r1", "r2"]),
]
N_OIL = 169
LATE_FRAMES = 80   # 末 4 ns（80 帧 × 50 ps）


def load_tsv(path):
    """返回 (diss_co2[], diss_n2[], free_co2[], free_n2[], Lz[])。"""
    cols = {"frame": 0, "diss_co2": 1, "diss_n2": 2, "free_co2": 3,
            "free_n2": 4, "Lz": 5, "V_oil": 6}
    rows = []
    with open(path) as f:
        header = f.readline().strip().split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for ln in f:
            t = ln.strip().split("\t")
            if len(t) < 7:
                continue
            rows.append([int(t[idx["diss_co2"]]), int(t[idx["diss_n2"]]),
                         int(t[idx["free_co2"]]), int(t[idx["free_n2"]]),
                         float(t[idx["Lz"]])])
    return rows


def mean(x):
    return sum(x) / len(x) if x else float("nan")


def sd(x):
    if len(x) < 2:
        return 0.0
    m = mean(x)
    return math.sqrt(sum((v - m) ** 2 for v in x) / (len(x) - 1))


def main():
    root = os.environ.get("P3_ROOT",
        "/home/hajimi/lammps_projects/guozhong_3phase/logs/phase1")
    print("=" * 100)
    print("§3.4 惰性自富集(M2)：闭盒气-油接触的 CO2 优先溶解与气相 N2 富集")
    print("口径：末窗(末 %.1f ns = %d 帧)平均；n_oil=%d" % (LATE_FRAMES * 50e-3, LATE_FRAMES, N_OIL))
    print("=" * 100)

    out_rows = []
    for case, y_init, n_co2_i, n_n2_i, seeds in CASES:
        d = os.path.join(root, case)
        per_seed = []
        for s in seeds:
            p = os.path.join(d, f"{case}_{s}_recenter.tsv")
            if not os.path.exists(p):
                print(f"  [缺] {case}_{s} recenter.tsv 不存在，跳过")
                continue
            rows = load_tsv(p)
            late = rows[-LATE_FRAMES:]
            diss_co2 = mean([r[0] for r in late])
            diss_n2 = mean([r[1] for r in late])
            free_co2 = mean([r[2] for r in late])
            free_n2 = mean([r[3] for r in late])
            n_gas = free_co2 + free_n2
            y_free = free_co2 / n_gas if n_gas > 0 else 0.0
            x_co2 = diss_co2 / N_OIL
            x_n2 = diss_n2 / N_OIL
            y_n2_free = free_n2 / n_gas if n_gas > 0 else 0.0
            # 全程对照（判断末窗口径的必要性）
            all_rows = rows
            a_free_co2 = mean([r[2] for r in all_rows])
            a_free_n2 = mean([r[3] for r in all_rows])
            y_free_all = a_free_co2 / (a_free_co2 + a_free_n2) if (a_free_co2 + a_free_n2) > 0 else 0.0
            per_seed.append(dict(seed=s, diss_co2=diss_co2, diss_n2=diss_n2,
                                 free_co2=free_co2, free_n2=free_n2,
                                 y_free=y_free, x_co2=x_co2, x_n2=x_n2,
                                 y_n2_free=y_n2_free, y_free_all=y_free_all))
        if not per_seed:
            continue
        # 跨 seed 平均
        def avg(k):
            return mean([r[k] for r in per_seed])
        def sdv(k):
            return sd([r[k] for r in per_seed])
        diss_co2, diss_n2 = avg("diss_co2"), avg("diss_n2")
        free_co2, free_n2 = avg("free_co2"), avg("free_n2")
        y_free = avg("y_free")
        y_free_all = avg("y_free_all")
        x_co2, x_n2 = avg("x_co2"), avg("x_n2")
        y_n2_free = avg("y_n2_free")
        # M2 量
        dy = y_init - y_free                    # 气相 CO2 下降
        frac_diss = diss_co2 / n_co2_i if n_co2_i > 0 else float("nan")   # 溶解占比
        # 选择性（油相 x_CO2/x_N2 ÷ 气相 y_CO2/y_N2；N2=0 或 CO2=0 时跳过）
        k_sel = float("nan")
        if n_co2_i > 0 and n_n2_i > 0 and x_n2 > 0 and y_free > 0 and y_n2_free > 0:
            k_sel = (x_co2 / x_n2) / (y_free / y_n2_free)
        print(f"\n[{case}]  y_init={y_init:.2f}  n_seeds={len(per_seed)}")
        print(f"  气相 CO2:  {y_init*100:.1f}% → {y_free*100:.1f}%  (Δy={dy*100:.1f}pt, 全程={y_free_all*100:.1f}%)")
        print(f"  气相 N2:   {(1-y_init)*100:.1f}% → {y_n2_free*100:.1f}%  (富集 +{(y_n2_free-(1-y_init))*100:.1f}pt)")
        print(f"  溶解 CO2 = {diss_co2:.1f} ± {sdv('diss_co2'):.1f} (占初始 {frac_diss*100:.0f}%)   "
              f"x_CO2={x_co2:.4f} ± {sdv('x_co2'):.4f}")
        print(f"  溶解 N2  = {diss_n2:.1f} ± {sdv('diss_n2'):.1f}   x_N2={x_n2:.4f} ± {sdv('x_n2'):.4f}")
        if not math.isnan(k_sel):
            print(f"  K_sel = {k_sel:.2f}")
        print(f"  [seed] " + "  ".join(f"{r['seed']}:y={r['y_free']*100:.1f}%" for r in per_seed))
        out_rows.append((case, y_init, y_free, dy, y_n2_free,
                         diss_co2, sdv("diss_co2"), frac_diss,
                         x_co2, sdv("x_co2"), x_n2, sdv("x_n2"), k_sel, len(per_seed)))

    # CSV
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "..", "results", "phase3_selfenrich.csv")
    out = os.path.abspath(out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        f.write("case,y_co2_init,y_co2_free,dy_co2,y_n2_free,n_diss_co2,sd_diss_co2,"
                "frac_diss,x_co2,sd_x_co2,x_n2,sd_x_n2,k_sel,n_seeds\n")
        for r in out_rows:
            f.write(",".join(str(v) for v in r) + "\n")
    print(f"\n[write] {out}")


if __name__ == "__main__":
    main()
