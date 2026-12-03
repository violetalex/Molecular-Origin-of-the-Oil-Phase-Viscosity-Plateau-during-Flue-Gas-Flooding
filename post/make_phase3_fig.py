#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_phase3_fig.py —— §3.4 惰性自富集(M2) 图（300 dpi 发表级）

读 analyze_phase3_selfenrich.py 产出的 phase3_selfenrich.csv，画：
  (a) 平衡气相 CO2 分数 y_CO2(free) vs 初始 y_CO2(init)（对角线=无自富集）
  (b) 溶解 CO2 占初始气相 CO2 的比例 frac_diss vs y_CO2(init)
输出 sim/results/phase3_selfenrich.png
"""
import os
import csv
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "results", "phase3_selfenrich.csv")
OUT = "/mnt/c/Users/Lenovo/Desktop/guozhonghouxulunw/sim/results/phase3_selfenrich.png"

rows = []
with open(CSV) as f:
    for r in csv.DictReader(f):
        rows.append(r)

X = [float(r["y_co2_init"]) for r in rows]
Yf = [float(r["y_co2_free"]) for r in rows]
Fd = [float(r["frac_diss"]) for r in rows]
Ny = [float(r["y_n2_free"]) for r in rows]

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 11,
    "axes.linewidth": 0.8,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.4, 3.6), dpi=300)

# (a) 平衡气相 CO2 分数 vs 初始
ax1.plot([0, 1], [0, 1], color="0.6", lw=0.9, ls="--", label="no depletion")
ax1.plot(X, Yf, "o-", ms=6, color="#1f77b4", lw=1.3, label=r"$y_{\mathrm{CO_2}}$ (free gas)")
ax1.set_xlabel(r"initial gas CO$_2$ fraction $y_{\mathrm{CO_2}}^{(0)}$")
ax1.set_ylabel(r"equilibrated gas CO$_2$ fraction")
ax1.set_xlim(0, 1.05)
ax1.set_ylim(0, 1.05)
ax1.grid(True, ls=":", lw=0.5, alpha=0.6)
ax1.legend(frameon=False, loc="upper left", fontsize=9)

# (b) 溶解占比
ax2.plot(X, [f * 100 for f in Fd], "s-", ms=6, color="#d62728", lw=1.3)
ax2.set_xlabel(r"initial gas CO$_2$ fraction $y_{\mathrm{CO_2}}^{(0)}$")
ax2.set_ylabel(r"dissolved CO$_2$ / initial gas CO$_2$ (%)")
ax2.set_xlim(0, 1.05)
ax2.grid(True, ls=":", lw=0.5, alpha=0.6)

fig.tight_layout()
os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT, dpi=300)
print(f"saved {OUT}")
for i, r in enumerate(rows):
    print(f"  y_init={X[i]:.2f}  y_free={Yf[i]:.3f}  N2_free={Ny[i]:.3f}  "
          f"frac_diss={Fd[i]*100:.0f}%")
