#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""check_geom_phase1.py —— V4 刚体/柔性几何 QC（协议 §10-V4，冒烟级）

输入: data.gas_oil（原子/键静态检查）+ geom_p1.dump（verify_geom_p1.in 产出，
custom dump: id mol type x y z + BOX BOUNDS）。

检查项（判据均为协议 V4 给定或【估计】）:
  1. N2: N-N 距离 = 1.10±0.001 Å（刚体键长，逐帧均值与极差）
  2. N2: dummy 位点(类型15) 偏离 N1-N2 中点 < 0.01 Å（逐帧最大值）
  3. 甲苯环: 折叠 RMS < 5°（平面拟合残差换算角，判据【估计】）
  4. CO2: r_CO 均值 = 1.16±0.02 Å（柔性谐波热涨落），且逐帧均值无漂移
     （线性斜率 |b| < 0.0005 Å/帧【估计】）
  5. 附带: data 文件分子计数与总电荷（与 V1 一致）

用法:
  python post/check_geom_phase1.py --data cases/gas_CO2_15/data.gas_oil \
      --dump cases/gas_CO2_15/geom_p1.dump \
      [--registry cases/phase1_cases.json --case gas_CO2_15]

退出码: 0 = 全部 PASS；1 = 任一项 FAIL 或文件缺失。
"""

import argparse
import json
import math
import os
import sys

# 判据
NN_TARGET = 1.10
NN_TOL = 0.001
DUMMY_TOL = 0.01
RING_FOLD_DEG = 5.0
RING_CC_A = 1.40          # 甲苯环 C-C 参考键长（角换算分母）
RCO_TARGET = 1.16
RCO_TOL = 0.02
RCO_SLOPE_LIMIT = 0.0005  # Å/帧【估计】


def parse_data(path):
    """解析 data 文件 → (atoms, bonds)。atoms[id] = (mol, type, x, y, z, q)。"""
    atoms = {}
    bonds = []
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            lines = fh.readlines()
    except OSError:
        return None, None
    i, n = 0, len(lines)
    while i < n:
        s = lines[i].strip()
        if s.startswith("Atoms"):
            i += 1
            while i < n and not lines[i].strip():
                i += 1
            while i < n and lines[i].strip():
                v = lines[i].split()
                if len(v) >= 7:
                    try:
                        aid = int(v[0])
                        atoms[aid] = (int(v[1]), int(v[2]),
                                      float(v[4]), float(v[5]), float(v[6]),
                                      float(v[3]))
                    except (ValueError, IndexError):
                        pass
                i += 1
        elif s.startswith("Bonds"):
            i += 1
            while i < n and not lines[i].strip():
                i += 1
            while i < n and lines[i].strip():
                v = lines[i].split()
                if len(v) >= 4:
                    try:
                        bonds.append((int(v[1]), int(v[2]), int(v[3])))
                    except ValueError:
                        pass
                i += 1
        else:
            i += 1
    return atoms, bonds


def parse_dump(path):
    """解析 custom dump → frames = [(box, coords)]，
    box = (xlo,xhi,ylo,yhi,zlo,zhi)，coords = {id: (x,y,z)}。"""
    frames = []
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            lines = fh.readlines()
    except OSError:
        return frames
    i, n = 0, len(lines)
    while i < n:
        if lines[i].startswith("ITEM: TIMESTEP"):
            i += 1
            try:
                step = int(lines[i].split()[0])
            except (ValueError, IndexError):
                step = -1
            i += 1
            while i < n and not lines[i].startswith("ITEM: BOX BOUNDS"):
                i += 1
            if i >= n:
                break
            i += 1
            box = []
            for _k in range(3):
                v = lines[i].split()
                box.append((float(v[0]), float(v[1])))
                i += 1
            while i < n and not lines[i].startswith("ITEM: ATOMS"):
                i += 1
            if i >= n:
                break
            cols = lines[i].split()[2:]
            i += 1
            coords = {}
            while i < n and lines[i].strip() and \
                    not lines[i].startswith("ITEM:"):
                v = lines[i].split()
                if len(v) >= len(cols):
                    rec = dict(zip(cols, v))
                    try:
                        coords[int(rec["id"])] = (float(rec["x"]),
                                                  float(rec["y"]),
                                                  float(rec["z"]))
                    except (KeyError, ValueError):
                        pass
                i += 1
            frames.append((step, box, coords))
        else:
            i += 1
    return frames


def min_image(dx, lo, hi):
    L = hi - lo
    return dx - L * round(dx / L)


def build_topology(atoms, bonds):
    """分子拓扑: mols = {mol: {type: [ids]}}；环序列（键类型5遍历）。"""
    mols = {}
    for aid, (mol, ty, x, y, z, q) in atoms.items():
        mols.setdefault(mol, {}).setdefault(ty, []).append(aid)
    ring_bonds = {}
    for bt, a1, a2 in bonds:
        if bt == 5:
            m = atoms[a1][0] if a1 in atoms else None
            if m is None or atoms.get(a2, (None,))[0] != m:
                continue
            ring_bonds.setdefault(m, {}).setdefault(a1, []).append(a2)
            ring_bonds.setdefault(m, {}).setdefault(a2, []).append(a1)
    # 环序列: 从任一环原子出发走一圈
    ring_seqs = {}
    for mol, adj in ring_bonds.items():
        if not adj:
            continue
        seq = [min(adj.keys())]
        while True:
            cur = seq[-1]
            nxts = [a for a in adj[cur] if a not in seq]
            if not nxts:
                break
            seq.append(nxts[0])
            if len(seq) == len(adj):
                break
        if len(seq) >= 5:
            ring_seqs[mol] = seq
    return mols, ring_seqs


def ring_fold(coords, seq, box):
    """平面拟合残差 → (d_rms, angle_rms_deg)。逐原子相对 r0 的最小映像位移
    （dump 为回卷坐标：跨边界环必须最小映像，否则平面法向为伪值）。"""
    r = [coords[a] for a in seq if a in coords]
    if len(r) < 5:
        return math.nan, math.nan
    def _mi(p1, p2):
        return tuple(min_image(p1[k] - p2[k], box[k][0], box[k][1])
                     for k in range(3))
    base = r[0]
    offs = [_mi(ri, base) for ri in r]
    v1 = offs[1]
    v2 = offs[3]
    nx = v1[1] * v2[2] - v1[2] * v2[1]
    ny = v1[2] * v2[0] - v1[0] * v2[2]
    nz = v1[0] * v2[1] - v1[1] * v2[0]
    norm = math.sqrt(nx * nx + ny * ny + nz * nz)
    if norm < 1e-12:
        return math.nan, math.nan
    nx, ny, nz = nx / norm, ny / norm, nz / norm
    ds = [o[0] * nx + o[1] * ny + o[2] * nz for o in offs]
    d_rms = math.sqrt(sum(d * d for d in ds) / len(ds))
    angs = [math.degrees(math.atan(abs(d) / RING_CC_A)) for d in ds]
    ang_rms = math.sqrt(sum(a * a for a in angs) / len(angs))
    return d_rms, ang_rms


def main(argv=None):
    ap = argparse.ArgumentParser(description="V4 刚体/柔性几何 QC")
    ap.add_argument("--data", required=True)
    ap.add_argument("--dump", required=True)
    ap.add_argument("--registry", default=None)
    ap.add_argument("--case", default=None)
    args = ap.parse_args(argv)

    atoms, bonds = parse_data(args.data)
    if atoms is None:
        print("GEOM_QC: FAIL — data 文件不存在或不可读: %s" % args.data)
        return 1
    frames = parse_dump(args.dump)
    if not frames:
        print("GEOM_QC: FAIL — dump 文件不存在或无可解析帧: %s" % args.dump)
        return 1

    mols, ring_seqs = build_topology(atoms, bonds)

    # 静态（data 文件）检查: N-N 距离（最小映像，40×40×160 为 gas_oil 固定盒）
    nn_static = []
    for mol, ty in mols.items():
        if 9 in ty and len(ty[9]) >= 2:
            a1, a2 = ty[9][0], ty[9][1]
            p1, p2 = atoms[a1], atoms[a2]
            d = math.sqrt(sum(
                (p1[i + 2] - p2[i + 2]
                 - (40.0, 40.0, 160.0)[i] * round((p1[i + 2] - p2[i + 2])
                                                  / (40.0, 40.0, 160.0)[i])) ** 2
                for i in range(3)))
            nn_static.append(d)

    # 逐帧统计
    nn_vals, dummy_vals, ring_vals, rco_vals = [], [], [], []
    for step, box, coords in frames:
        Lx = box[0][1] - box[0][0]
        Ly = box[1][1] - box[1][0]
        Lz = box[2][1] - box[2][0]
        # N2
        for mol, ty in mols.items():
            if 9 in ty and len(ty[9]) == 2 and 15 in ty:
                a1, a2 = ty[9][0], ty[9][1]
                if a1 in coords and a2 in coords:
                    p1, p2 = coords[a1], coords[a2]
                    d = math.sqrt(
                        min_image(p1[0] - p2[0], box[0][0], box[0][1]) ** 2
                        + min_image(p1[1] - p2[1], box[1][0], box[1][1]) ** 2
                        + min_image(p1[2] - p2[2], box[2][0], box[2][1]) ** 2)
                    nn_vals.append(d)
                if 15 in ty and ty[15] and ty[15][0] in coords \
                        and a1 in coords and a2 in coords:
                    p1, p2, pd = coords[a1], coords[a2], coords[ty[15][0]]
                    # 刚体 N-d-N: dummy 为中点 ⟺ d(dummy,N1)=d(dummy,N2)=0.55 Å。
                    # 直接比较回卷坐标中点会在跨界时退化为 L/2 伪差，故用双距离判据。
                    d1 = math.sqrt(sum(
                        min_image(pd[k] - p1[k], box[k][0], box[k][1]) ** 2
                        for k in range(3)))
                    d2 = math.sqrt(sum(
                        min_image(pd[k] - p2[k], box[k][0], box[k][1]) ** 2
                        for k in range(3)))
                    dev = max(abs(d1 - 0.55), abs(d2 - 0.55))
                    dummy_vals.append(dev)
        # 甲苯环
        for mol, seq in ring_seqs.items():
            d_rms, ang_rms = ring_fold(coords, seq, box)
            if not math.isnan(ang_rms):
                ring_vals.append(ang_rms)
        # CO2
        for mol, ty in mols.items():
            if 7 in ty and 8 in ty and len(ty[8]) == 2:
                ca = ty[7][0]
                if ca not in coords:
                    continue
                pc = coords[ca]
                ds = []
                for oa in ty[8]:
                    if oa not in coords:
                        continue
                    po = coords[oa]
                    ds.append(math.sqrt(
                        min_image(pc[0] - po[0], box[0][0], box[0][1]) ** 2
                        + min_image(pc[1] - po[1], box[1][0], box[1][1]) ** 2
                        + min_image(pc[2] - po[2], box[2][0], box[2][1]) ** 2))
                if len(ds) == 2:
                    rco_vals.append(sum(ds) / 2.0)

    def _ms(vals):
        if not vals:
            return math.nan, math.nan, 0
        m = sum(vals) / len(vals)
        sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1)) \
            if len(vals) > 1 else 0.0
        return m, sd, len(vals)

    print("GEOM_QC: dump 帧数=%d, 原子数=%d" % (len(frames), len(atoms)))
    results = []
    # 1. N-N
    m, sd, cnt = _ms(nn_vals)
    ok1 = abs(m - NN_TARGET) <= NN_TOL
    results.append(ok1)
    print("N-N 距离: mean=%.4f Å sd=%.4f 范围=[%.4f, %.4f] (%d 样本) → %s "
          "(判据 1.10±0.001)"
          % (m, sd, min(nn_vals) if nn_vals else math.nan,
             max(nn_vals) if nn_vals else math.nan, cnt,
             "PASS" if ok1 else "FAIL"))
    if nn_static:
        print("  data 文件静态 N-N: %.4f Å（构建端核对）" % nn_static[0])
    # 2. dummy 中点
    m, sd, cnt = _ms(dummy_vals)
    ok2 = m < DUMMY_TOL and (max(dummy_vals) if dummy_vals else 9e9) < DUMMY_TOL
    results.append(ok2)
    print("N2 dummy 中点偏差: mean=%.5f Å max=%.5f (%d 样本) → %s (判据 <0.01)"
          % (m, max(dummy_vals) if dummy_vals else math.nan, cnt,
             "PASS" if ok2 else "FAIL"))
    # 3. 环折叠
    m, sd, cnt = _ms(ring_vals)
    ok3 = m < RING_FOLD_DEG
    results.append(ok3)
    print("甲苯环折叠 RMS: mean=%.2f° sd=%.2f (%d 环·帧样本) → %s (判据 <%.0f°)"
          % (m, sd, cnt, "PASS" if ok3 else "FAIL", RING_FOLD_DEG))
    # 4. CO2 r_CO
    m, sd, cnt = _ms(rco_vals)
    ok4 = abs(m - RCO_TARGET) <= RCO_TOL
    results.append(ok4)
    print("CO2 r_CO: mean=%.4f Å sd=%.4f (%d 样本) → %s (判据 1.16±0.02)"
          % (m, sd, cnt, "PASS" if ok4 else "FAIL"))
    # r_CO 漂移（按帧均值线性拟合斜率）
    per_frame = []
    for step, box, coords in frames:
        ds = []
        for mol, ty in mols.items():
            if 7 in ty and 8 in ty and len(ty[8]) == 2:
                ca = ty[7][0]
                if ca not in coords:
                    continue
                pc = coords[ca]
                dds = []
                for oa in ty[8]:
                    if oa not in coords:
                        continue
                    po = coords[oa]
                    dds.append(math.sqrt(
                        min_image(pc[0] - po[0], box[0][0], box[0][1]) ** 2
                        + min_image(pc[1] - po[1], box[1][0], box[1][1]) ** 2
                        + min_image(pc[2] - po[2], box[2][0], box[2][1]) ** 2))
                if len(dds) == 2:
                    ds.append(sum(dds) / 2.0)
        if ds:
            per_frame.append(sum(ds) / len(ds))
    if len(per_frame) >= 3:
        xi = list(range(len(per_frame)))
        mx = sum(xi) / len(xi)
        my = sum(per_frame) / len(per_frame)
        cov = sum((x - mx) * (y - my) for x, y in zip(xi, per_frame))
        var = sum((x - mx) ** 2 for x in xi)
        slope = cov / var if var > 0 else 0.0
        ok_drift = abs(slope) < RCO_SLOPE_LIMIT
        print("CO2 r_CO 逐帧均值漂移: 斜率=%.6f Å/帧 → %s (判据 |b|<%.4f)"
              % (slope, "PASS" if ok_drift else "FAIL", RCO_SLOPE_LIMIT))
        results.append(ok_drift)
    else:
        print("CO2 r_CO 漂移: N/A（帧数不足）")
    # 5. 计数 + 总电荷（若提供 registry）
    if args.registry and args.case:
        with open(args.registry, encoding="utf-8") as fh:
            reg = json.load(fh).get(args.case, {})
        n_oil = n_co2 = n_n2 = 0
        qsum = 0.0
        for aid, (mol, ty, x, y, z, q) in atoms.items():
            qsum += q
            if ty in (5, 6, 10, 11):
                n_oil += 0
        mol_sets = {"oil": set(), "co2": set(), "n2": set()}
        for aid, (mol, ty, x, y, z, q) in atoms.items():
            if ty in (5, 6, 10, 11):
                mol_sets["oil"].add(mol)
            elif ty in (7, 8):
                mol_sets["co2"].add(mol)
            elif ty in (9, 15):
                mol_sets["n2"].add(mol)
        okc = (len(mol_sets["oil"]) == reg.get("n_oil", -1)
               and len(mol_sets["co2"]) == reg.get("n_co2_init", -1)
               and len(mol_sets["n2"]) == reg.get("n_n2_init", -1))
        okq = abs(qsum) < 1e-6
        results.append(okc and okq)
        print("data 计数/电荷: oil=%d CO2=%d N2=%d q=%.6f → %s"
              % (len(mol_sets["oil"]), len(mol_sets["co2"]),
                 len(mol_sets["n2"]), qsum,
                 "PASS" if (okc and okq) else "FAIL"))

    overall = all(results)
    print("GEOM_QC: %s" % ("PASS" if overall else "FAIL"))
    return 0 if overall else 1


if __name__ == "__main__":
    sys.exit(main())
