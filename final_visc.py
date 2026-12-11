# -*- coding: utf-8 -*-
"""final_visc.py —— 全部 GK 数据（r1+r2[+r3]）合并，输出最终黏度表（dt 修正后）。"""
import sys
sys.path.insert(0, "post")
from gk_analyze import parse_gk, combine, running_integral, eta_pas, exp_tail_fit

BASE = "cases/phase2_visc/"

# (name, label, dt_md, V_avg, [files], 平台/尾拟合区间)
POINTS = [
    ("x00", "CO2 x=0.0  ", 2.0, 72942.1, ["x00_r1.gk2.dat", "x00_r2.gk2.dat"], (30, 60)),
    ("x02", "CO2 x=0.2  ", 2.0, 76957.7, ["x02_r1.gk2.dat", "x02_r2.gk2.dat"], (30, 60)),
    ("x04", "CO2 x=0.4  ", 2.0, 80451.7, ["x04_r1.gk2.dat", "x04_r2.gk2.dat"], (30, 60)),
    ("x06", "CO2 x=0.6  ", 2.0, 83030.9, ["x06_r1.gk2.dat", "x06_r2.gk2.dat"], (30, 60)),
    ("x08", "CO2 x=0.8  ", 2.0, 87458.9, ["x08_r1.gk2.dat", "x08_r2.gk2.dat"], (30, 60)),
    ("x10", "CO2 x=1.0  ", 2.0, 91250.7, ["x10_r1.gk2.dat", "x10_r2.gk2.dat", "x10_r3.gk2.dat"], (30, 60)),
    ("x15", "CO2 x=1.5  ", 2.0, 102196.0, ["x15_r1.gk2.dat", "x15_r2.gk2.dat", "x15_r3.gk2.dat"], (30, 60)),
    ("x20", "CO2 x=2.0  ", 2.0, 111560.1, ["x20_r1.gk2.dat", "x20_r2.gk2.dat", "x20_r3.gk2.dat"], (30, 60)),
    ("x30", "CO2 x=3.0  ", 2.0, 133368.2, ["x30_r1.gk2.dat", "x30_r2.gk2.dat", "x30_r3.gk2.dat"], (30, 60)),
    ("n02", "N2  x=0.2  ", 0.5, 77090.5, ["n02_r1.gk2.dat", "n02_r2.gk2.dat"], (8, 20)),
    ("n04", "N2  x=0.4  ", 0.5, 80954.0, ["n04_r1.gk2.dat", "n04_r2.gk2.dat"], (8, 20)),
]


def analyze(files, V, T, dt_md, t0, t1):
    parsed = [parse_gk(BASE + f) for f in files]
    td, nc, C = combine(parsed)
    Cm = [sum(C[k][j] for k in range(5)) / 5.0 for j in range(len(td))]
    S, dt = running_integral(td, Cm, dt_md)
    fac = eta_pas(V, T)
    # 平台值：区间末端的运行积分（t1）
    j1 = int(round(t1 * 1000 / dt))
    eta_plat = fac * S[j1] * 1000  # mPa·s
    # 指数尾拟合
    fit = exp_tail_fit(td, Cm, t0, t1, dt_md)
    eta_total = None
    if fit is not None:
        A, tau_fs, r2, _, _ = fit
        j0 = int(round(t0 * 1000 / dt))
        eta_total = (fac * S[j0] + fac * A * tau_fs) * 1000
    return eta_plat, eta_total, (dt / (td[1] - td[0])) if td[1] != td[0] else dt_md


print(f"{'体系':<12} {'dt':<4} {'η@平台(mPa·s)':<14} {'η@尾拟合(mPa·s)':<14} {'副本数'}")
print("-" * 60)
results = {}
for name, label, dt_md, V, files, (t0, t1) in POINTS:
    eta_plat, eta_total, _ = analyze(files, V, 350.0, dt_md, t0, t1)
    results[name] = (eta_plat, eta_total)
    tail = f"{eta_total:.3f}" if eta_total is not None else "n/a"
    print(f"{label:<12} {dt_md:<4} {eta_plat:<14.3f} {tail:<14} {len(files)}")

print()
print("== 相对黏度 μ/μ_dead（以 x00 为基准） ==")
eta0 = results["x00"][0]
for name, label, *_ in POINTS:
    e = results[name][0]
    print(f"{label.strip():<16} μ/μ_dead = {e/eta0:.3f}")
