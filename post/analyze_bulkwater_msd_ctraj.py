#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_bulkwater_msd_ctraj.py —— §3.5 独立复核：从 C 原子轨迹直接算分子 MSD

读 cases/phase3_waterfilm/bulk/r1_ctraj.dump（dump c_co2 custom，11 个 C 原子，
帧间隔 1000 步=1 ps，dt=1 fs），逐原子最小像展开跨周期位移，多时间原点平均，
MSD(tau) = <|r(t+tau)-r(t)|^2>，拟合线性段得 D_CO2(water) = slope/6。

与 fix ave/time 的 c_m_co2[1] 互为独立复核（后者单时间原点）。纯 stdlib。
"""
import os

ROOT = "/home/hajimi/lammps_projects/guozhong_3phase/cases/phase3_waterfilm"
PREFIX = "bulk/r1"
L = 22.0              # 立方盒边长 Å（pp pp pp）
SKIP_PS = 50.0        # 跳过弹道区
FILMS_A = [10.0, 20.0, 50.0, 100.0]


def read_frames(path):
    frames = []
    cur = None
    state = None
    box = None
    with open(path) as f:
        for line in f:
            s = line.split()
            if not s:
                continue
            if s[0] == "ITEM:":
                if s[1] == "TIMESTEP":
                    state = "ts"
                elif s[1] == "NUMBER":
                    state = "num"
                elif s[1] == "BOX":
                    state = "box"
                elif s[1] == "ATOMS":
                    state = "atoms"
                continue
            if state == "ts":
                cur = []
                frames.append(cur)
                state = None
            elif state == "box":
                state = None
            elif state == "atoms":
                if cur is not None:
                    aid = int(s[0])
                    x, y, z = float(s[2]), float(s[3]), float(s[4])
                    cur.append((aid, x, y, z))
    return frames


def unwrap(frames, L):
    """逐原子最小像展开，返回 dict aid -> list[ (x,y,z) 展开坐标 ]。"""
    pos = {}       # aid -> [ (x,y,z) ]
    prev = {}
    for fr in frames:
        seen = set()
        for aid, x, y, z in fr:
            seen.add(aid)
            if aid not in pos:
                pos[aid] = [(x, y, z)]
                prev[aid] = (x, y, z)
            else:
                px, py, pz = prev[aid]
                # 最小像位移
                dx = x - px
                dy = y - py
                dz = z - pz
                dx -= L * round(dx / L)
                dy -= L * round(dy / L)
                dz -= L * round(dz / L)
                nx, ny, nz = pos[aid][-1][0] + dx, pos[aid][-1][1] + dy, pos[aid][-1][2] + dz
                pos[aid].append((nx, ny, nz))
                prev[aid] = (x, y, z)
    return pos


def msd(pos, dt_ps=1.0, max_lag=None):
    """多时间原点 MSD。返回 (taus, msd)。"""
    nframes = min(len(v) for v in pos.values())
    na = len(pos)
    if max_lag is None:
        max_lag = nframes // 2
    msd_sum = [0.0] * (max_lag + 1)
    cnt = [0] * (max_lag + 1)
    for aid, tr in pos.items():
        tr = tr[:nframes]
        for t0 in range(nframes - max_lag):
            x0, y0, z0 = tr[t0]
            for lag in range(1, max_lag + 1):
                x1, y1, z1 = tr[t0 + lag]
                d2 = (x1 - x0) ** 2 + (y1 - y0) ** 2 + (z1 - z0) ** 2
                msd_sum[lag] += d2
                cnt[lag] += 1
    taus = [lag * dt_ps for lag in range(max_lag + 1)]
    msd = [msd_sum[lag] / cnt[lag] if cnt[lag] else 0.0 for lag in range(max_lag + 1)]
    return taus, msd


def linfit(x, y):
    n = len(x)
    sx = sum(x); sy = sum(y)
    sxx = sum(xi * xi for xi in x)
    sxy = sum(xi * yi for xi, yi in zip(x, y))
    denom = n * sxx - sx * sx
    if denom == 0:
        return 0.0, 0.0, 0.0
    slope = (n * sxy - sx * sy) / denom
    inter = (sy - slope * sx) / n
    ymean = sy / n
    ss_tot = sum((yi - ymean) ** 2 for yi in y)
    ss_res = sum((yi - (slope * xi + inter)) ** 2 for xi, yi in zip(x, y))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return slope, inter, r2


def main():
    path = os.path.join(ROOT, f"{PREFIX}_ctraj.dump")
    frames = read_frames(path)
    print(f"frames={len(frames)} atoms/frame={len(frames[0]) if frames else 0}")
    pos = unwrap(frames, L)
    taus, m = msd(pos, dt_ps=1.0, max_lag=min(300, len(frames) // 2))
    # 跳过弹道区后拟合
    sel_t = [t for t in taus if t >= SKIP_PS]
    sel_m = [m[i] for i, t in enumerate(taus) if t >= SKIP_PS]
    slope, inter, r2 = linfit(sel_t, sel_m)
    D_A2ps = slope / 6.0
    D_cm2s = D_A2ps * 1e-4
    print(f"MSD linear fit over {sel_t[0]:.0f}-{sel_t[-1]:.0f} ps:")
    print(f"  D_CO2(w) = {D_A2ps:.4f} A^2/ps = {D_cm2s:.4e} cm^2/s  (R2={r2:.4f})")
    print()
    print("膜厚穿透时间 t_diff = L^2/(2D):")
    for Lf in FILMS_A:
        t_ps = Lf * Lf / (2.0 * D_A2ps)
        print(f"  L = {Lf:5.1f} A -> t_diff = {t_ps:8.1f} ps = {t_ps/1000.0:6.3f} ns")
    # 打印 MSD 前若干点供人工核对
    print("\nMSD(tau) sample (ps, A^2):")
    for i in [0, 10, 25, 50, 100, 150, 200, 250, 300]:
        if i < len(taus):
            print(f"  {taus[i]:6.0f}  {m[i]:8.2f}")


if __name__ == "__main__":
    main()
