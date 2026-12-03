#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_phase2_fig.py —— Phase 2 黏度-浓度律 μ(x_CO2) 图（300 dpi 发表级）。

读 analyze_phase2_gk.py 产出的 phase2_gk_summary.csv，画：
  (a) μ[mPa·s] vs x_CO2（绝对黏度）
  (b) μ/μ(x00) vs x_CO2（相对降黏，论文主图）
输出 sim/results/phase2_visc.png
"""
import os
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "cases", "phase2_visc", "phase2_gk_summary.csv")
OUT = "/mnt/c/Users/Lenovo/Desktop/guozhonghouxulunw/sim/results/phase2_visc.png"

rows = []
with open(CSV) as f:
    for r in csv.DictReader(f):
        rows.append((float(r["x_CO2"]), float(r["eta_mPas"])))

if not rows:
    print("[no data] phase2_gk_summary.csv 为空；先跑 analyze_phase2_gk.py")
    raise SystemExit(0)

rows.sort()
X = [r[0] for r in rows]
E = [r[1] for r in rows]
mu0 = E[0]

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 11,
    "axes.linewidth": 0.8,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.4, 3.6), dpi=300)

# (a) 绝对黏度
ax1.plot(X, E, "o-", ms=6, color="#1f77b4", lw=1.2)
ax1.set_xlabel(r"$x_{\mathrm{CO_2}}$  (CO$_2$ / oil molecule)")
ax1.set_ylabel(r"$\mu$ (mPa$\cdot$s)")
ax1.grid(True, ls=":", lw=0.5, alpha=0.6)

# (b) 相对黏度
ax2.plot(X, [e / mu0 for e in E], "s-", ms=6, color="#d62728", lw=1.2)
ax2.axhline(1.0, color="0.6", lw=0.8, ls="--")
ax2.set_xlabel(r"$x_{\mathrm{CO_2}}$  (CO$_2$ / oil molecule)")
ax2.set_ylabel(r"$\mu/\mu_{\mathrm{dead}}$")
ax2.grid(True, ls=":", lw=0.5, alpha=0.6)

fig.tight_layout()
os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT, dpi=300)
print(f"saved {OUT}")
for x, e in rows:
    print(f"  x_CO2={x:.1f}  μ={e:.4f} mPa·s  μ/μ0={e/mu0:.4f}")
