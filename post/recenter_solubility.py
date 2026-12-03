#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""recenter_solubility.py —— 逐帧重居中溶解度提取器（生产主口径）

背景（2026-10-25 闸门 v5 判读定谳）: 气-油两相 gas_oil 布局为 p p p 自由油板，
  油板质心在 z 向自由振荡 ±35 Å（周期 ~1 ns）。ave/chunk 100 ps 窗的时间平均
  把油板剖面抹宽（plateau 变宽、GDS 边缘偏窄），使气区裁判压偏低（~135 vs
  dump 口径 ~145）且 x_CO2 对油阈值脆弱。本脚本改用逐帧 dump（每 50 ps）：
  每帧按油质心圆周重居中 → 逐帧独立 bin 剖面 → 跨帧平均，彻底消除抹宽。

纯标准库（无 numpy）。据实原则：只读 dump 真实原子坐标，无外推。

输入: LAMMPS 逐帧 dump（多 TIMESTEP 块，ATOMS id mol type x y z）。
输出: 逐帧溶解计数 + 跨帧平均的 x_CO2/x_N2 与重居中剖面。

用法:
  python post/recenter_solubility.py --dump <prefix>_frames.dump \
      --n-oil 169 --n-co2 82 --n-n2 465 --T 350 --out <prefix>_recenter.tsv
"""

import argparse
import math

OIL_TYPES = {5, 6, 10, 11}
CO2_TYPES = {7, 8}
N2_TYPES = {9, 15}


def _circular_mean_z(zs, Lz, zlo):
    """圆周平均 z（处理 PBC 回卷的油板质心）。返回 [zlo, zlo+Lz) 内的质心 z。"""
    theta = [2.0 * math.pi * (z - zlo) / Lz for z in zs]
    sx = sum(math.sin(t) for t in theta)
    cx = sum(math.cos(t) for t in theta)
    mean_theta = math.atan2(sx, cx)
    return zlo + (mean_theta % (2.0 * math.pi)) * Lz / (2.0 * math.pi)


def _wrap(z, Lz, zlo):
    """回卷到 [zlo, zlo+Lz)。"""
    z = z - zlo
    z = z - Lz * math.floor(z / Lz)
    return z + zlo


def _recenter(z, com, Lz, zlo):
    """把 z 平移使油质心落在盒中心 [zlo+Lz/2]。返回 [zlo, zlo+Lz)。"""
    center = zlo + Lz / 2.0
    return _wrap(z - com + center, Lz, zlo)


def read_frames2(dump):
    """逐帧生成 (Lz, zlo, atoms)，atoms = [(mol, type, z)]。"""
    lines = open(dump).read().splitlines()
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i]
        if line.startswith("ITEM: TIMESTEP"):
            i += 1
            while i < n and not lines[i].startswith("ITEM: NUMBER OF ATOMS"):
                i += 1
            n_atoms = int(lines[i + 1]); i += 2
            # box bounds: skip 'ITEM: BOX BOUNDS', then 3 lines x,y,z
            while i < n and not lines[i].startswith("ITEM: BOX BOUNDS"):
                i += 1
            i += 1
            xlo, xhi = [float(v) for v in lines[i].split()]; i += 1
            ylo, yhi = [float(v) for v in lines[i].split()]; i += 1
            zlo, zhi = [float(v) for v in lines[i].split()]; i += 1
            Lz = zhi - zlo
            # atoms header
            while i < n and not lines[i].startswith("ITEM: ATOMS"):
                i += 1
            hdr = lines[i].split()[2:]; i += 1
            idx = {name: k for k, name in enumerate(hdr)}
            atoms = []
            for _ in range(n_atoms):
                t = lines[i].split(); i += 1
                atoms.append((int(t[idx['mol']]), int(t[idx['type']]), float(t[idx['z']])))
            yield Lz, zlo, atoms
        else:
            i += 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", required=True)
    ap.add_argument("--n-oil", type=int, required=True)
    ap.add_argument("--n-co2", type=int, required=True)
    ap.add_argument("--n-n2", type=int, required=True)
    ap.add_argument("--T", type=float, default=350.0)
    ap.add_argument("--out", default="recenter.tsv")
    ap.add_argument("--bin", type=float, default=1.0)
    ap.add_argument("--gds-frac", type=float, default=0.5)
    ap.add_argument("--delta", type=float, default=8.0)
    args = ap.parse_args()

    n_frames = 0
    acc_oil = None
    acc_co2 = None
    acc_n2 = None
    n_diss_co2 = []
    n_diss_n2 = []
    n_free_co2 = []
    n_free_n2 = []
    Lz_hist = []
    V_oil_hist = []

    nb = None   # 固定 bin 网格（首帧 Lz 决定；后续帧 Lz 微变用 clamp 兜底）
    for Lz, zlo, atoms in read_frames2(args.dump):
        n_frames += 1
        Lz_hist.append(Lz)
        if nb is None:
            nb = int(math.ceil(Lz / args.bin))
            acc_oil = [0.0] * nb
            acc_co2 = [0.0] * nb
            acc_n2 = [0.0] * nb

        # 油原子 z（圆周质心）
        oil_z = [a[2] for a in atoms if a[1] in OIL_TYPES]
        if not oil_z:
            continue
        com = _circular_mean_z(oil_z, Lz, zlo)

        # 分子 COM（重居中后）
        from collections import defaultdict
        molz = defaultdict(list)
        for mol, ty, z in atoms:
            molz[mol].append((ty, _recenter(z, com, Lz, zlo)))
        def kind(ts):
            if any(t in OIL_TYPES for t in ts):
                return 'oil'
            if any(t in CO2_TYPES for t in ts):
                return 'co2'
            if any(t in N2_TYPES for t in ts):
                return 'n2'
            return 'other'
        mol_info = {}
        for mol, pts in molz.items():
            ts = [t for t, z in pts]
            mol_info[mol] = (kind(ts), sum(z for t, z in pts) / len(pts))

        # 重居中油剖面（按位点，非分子）
        center = zlo + Lz / 2.0
        for mol, ty, z in atoms:
            rz = _recenter(z, com, Lz, zlo)
            ib = int((rz - zlo) / args.bin)
            if ib < 0:
                ib = 0
            elif ib >= nb:
                ib = nb - 1
            if ty in OIL_TYPES:
                acc_oil[ib] += 1.0
            elif ty in CO2_TYPES:
                acc_co2[ib] += 1.0
            elif ty in N2_TYPES:
                acc_n2[ib] += 1.0

        # 本帧油剖面（用累计差不方便；直接重算本帧）
        ho = [0.0] * nb
        for mol, ty, z in atoms:
            if ty in OIL_TYPES:
                ib = int((_recenter(z, com, Lz, zlo) - zlo) / args.bin)
                if ib < 0:
                    ib = 0
                elif ib >= nb:
                    ib = nb - 1
                ho[ib] += 1.0
        peak = max(ho) if ho else 0.0
        if peak <= 0:
            continue
        thr = args.gds_frac * peak
        slab_bins = [k for k in range(nb) if ho[k] > thr]
        if not slab_bins:
            continue
        z_lo = slab_bins[0] * args.bin + zlo
        z_hi = (slab_bins[-1] + 1) * args.bin + zlo
        V_oil_hist.append(40.0 * 40.0 * (z_hi - z_lo))

        d_co2 = sum(1 for m, (k, zc) in mol_info.items() if k == 'co2' and z_lo <= zc <= z_hi)
        d_n2 = sum(1 for m, (k, zc) in mol_info.items() if k == 'n2' and z_lo <= zc <= z_hi)
        n_diss_co2.append(d_co2)
        n_diss_n2.append(d_n2)
        n_free_co2.append(args.n_co2 - d_co2)
        n_free_n2.append(args.n_n2 - d_n2)

    if n_frames == 0:
        print("NO FRAMES READ")
        return

    def mean(x):
        return sum(x) / len(x) if x else float('nan')

    def sd(x):
        if len(x) < 2:
            return 0.0
        m = mean(x)
        return math.sqrt(sum((v - m) ** 2 for v in x) / (len(x) - 1))

    def se(x):
        n = len(x)
        return sd(x) / math.sqrt(n) if n > 0 else float('nan')

    n_oil = args.n_oil
    x_co2 = mean(n_diss_co2) / n_oil
    x_n2 = mean(n_diss_n2) / n_oil
    y_co2 = mean(n_free_co2) / (mean(n_free_co2) + mean(n_free_n2))

    print("frames=%d  mean Lz=%.3f A" % (n_frames, mean(Lz_hist)))
    print("dissolved CO2 = %.2f ± %.2f (SE %.2f)" % (mean(n_diss_co2), sd(n_diss_co2), se(n_diss_co2)))
    print("dissolved N2  = %.2f ± %.2f (SE %.2f)" % (mean(n_diss_n2), sd(n_diss_n2), se(n_diss_n2)))
    print("free CO2 = %.2f   free N2 = %.2f" % (mean(n_free_co2), mean(n_free_n2)))
    print("x_CO2 = %.5f   x_N2 = %.5f   y_CO2(free) = %.4f" % (x_co2, x_n2, y_co2))
    print("V_oil (GDS) = %.0f ± %.0f A^3" % (mean(V_oil_hist), sd(V_oil_hist)))

    # 写 TSV
    with open(args.out, 'w') as f:
        f.write("frame\tdiss_co2\tdiss_n2\tfree_co2\tfree_n2\tLz\tV_oil\n")
        for i in range(len(n_diss_co2)):
            f.write("%d\t%d\t%d\t%d\t%d\t%.3f\t%.1f\n" % (
                i + 1, n_diss_co2[i], n_diss_n2[i], n_free_co2[i], n_free_n2[i],
                Lz_hist[i], V_oil_hist[i]))
    print("wrote %s" % args.out)

    # 重居中平均剖面（油 / CO2 / N2）
    with open(args.out.replace('.tsv', '_profile.dat'), 'w') as f:
        f.write("# z(A)  oil  co2  n2  (recentered site density per frame)\n")
        for k in range(len(acc_oil)):
            zc = zlo + (k + 0.5) * args.bin
            f.write("%.2f %.4f %.4f %.4f\n" % (
                zc, acc_oil[k] / n_frames, acc_co2[k] / n_frames, acc_n2[k] / n_frames))
    print("wrote %s" % args.out.replace('.tsv', '_profile.dat'))


if __name__ == "__main__":
    main()
