#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_build_p1.py —— Phase 1 五案例 data.gas_oil 构建自检（冒烟级，纯静态）

对每个案例核对:
  1. 原子总数 = 3548（协议登记表推导: 油 1907 + 气 547×3 = 1641）
  2. 分子计数与登记表一致（oil=169, CO2/N2 按 y_co2_init）
  3. 总电荷 = 0（±1e-6 e）
  4. N2 静态 N-N = 1.10±0.001 Å（刚体几何构建端精确值）
  5. N2 dummy(类型15) 偏离 N-N 中点 < 0.01 Å
  6. CO2 静态 r_CO = 1.16±0.001 Å（每分子两条键）
  7. 甲苯环: 每 TOL 分子 6 条 ring 键（类型5），环原子 6 个
用法: python verify_build_p1.py <registry_json> <cases_root>
"""

import json
import math
import os
import sys

CASES = ["gas_N2", "gas_CO2_15", "gas_CO2_30", "gas_CO2_50", "gas_CO2_100"]


def parse_data(path):
    atoms = {}
    bonds = []
    box = [0.0, 0.0, 0.0]
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.readlines()
    i, n = 0, len(lines)
    while i < n:
        s = lines[i].strip()
        v = s.split()
        if len(v) == 4 and v[2] == "xlo" and v[3] == "xhi":
            box[0] = float(v[1]) - float(v[0])
        elif len(v) == 4 and v[2] == "ylo" and v[3] == "yhi":
            box[1] = float(v[1]) - float(v[0])
        elif len(v) == 4 and v[2] == "zlo" and v[3] == "zhi":
            box[2] = float(v[1]) - float(v[0])
        if s.startswith("Atoms"):
            i += 1
            while i < n and not lines[i].strip():
                i += 1
            while i < n and lines[i].strip():
                v = lines[i].split()
                if len(v) >= 7:
                    try:
                        ix = int(v[7]) if len(v) > 7 else 0
                        iy = int(v[8]) if len(v) > 8 else 0
                        iz = int(v[9]) if len(v) > 9 else 0
                        atoms[int(v[0])] = (int(v[1]), int(v[2]), float(v[3]),
                                            float(v[4]), float(v[5]), float(v[6]),
                                            ix, iy, iz)
                    except ValueError:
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
    return atoms, bonds, box


def dist(p1, p2, box=(40.0, 40.0, 160.0)):
    """展开坐标距离（p = (aid, coords, images)；用 data 文件镜像旗标恢复连续性）。"""
    return math.sqrt(sum(
        (p1[1][k] + p1[2][k] * box[k] - p2[1][k] - p2[2][k] * box[k]) ** 2
        for k in range(3)))


def main():
    if len(sys.argv) < 3:
        print("用法: python verify_build_p1.py <registry> <cases_root>")
        return 2
    with open(sys.argv[1], encoding="utf-8") as fh:
        reg_all = json.load(fh)
    root = sys.argv[2]
    all_ok = True
    for cname in CASES:
        reg = reg_all[cname]
        path = os.path.join(root, cname, "data.gas_oil")
        if not os.path.isfile(path):
            print("[%s] FAIL: data.gas_oil 不存在" % cname)
            all_ok = False
            continue
        atoms, bonds, box = parse_data(path)
        mols = {}
        for aid, (mol, ty, q, x, y, z, ix, iy, iz) in atoms.items():
            mols.setdefault(mol, {}).setdefault(ty, []).append(
                (aid, (x, y, z), (ix, iy, iz)))
        n_oil = n_co2 = n_n2 = 0
        qsum = 0.0
        n_oil_atoms = 0
        for aid, (mol, ty, q, x, y, z, ix, iy, iz) in atoms.items():
            qsum += q
            if ty in (5, 6, 10, 11):
                n_oil_atoms += 1
        mol_sets = {"oil": set(), "co2": set(), "n2": set()}
        for mol, ty in mols.items():
            ts = set(ty.keys())
            if ts <= {5, 6, 10, 11}:
                mol_sets["oil"].add(mol)
            elif ts <= {7, 8}:
                mol_sets["co2"].add(mol)
            elif ts <= {9, 15}:
                mol_sets["n2"].add(mol)
        n_oil = len(mol_sets["oil"])
        n_co2 = len(mol_sets["co2"])
        n_n2 = len(mol_sets["n2"])
        checks = []
        checks.append(("原子数=3548", len(atoms) == 3548,
                       "n=%d" % len(atoms)))
        checks.append(("oil=169", n_oil == reg["n_oil"],
                       "oil=%d" % n_oil))
        checks.append(("CO2=%d" % reg["n_co2_init"], n_co2 == reg["n_co2_init"],
                       "CO2=%d" % n_co2))
        checks.append(("N2=%d" % reg["n_n2_init"], n_n2 == reg["n_n2_init"],
                       "N2=%d" % n_n2))
        checks.append(("油原子=1907", n_oil_atoms == 1907,
                       "油原子=%d" % n_oil_atoms))
        checks.append(("总电荷=0", abs(qsum) < 1e-6, "q=%.6f" % qsum))
        # N2 静态几何
        nn_all, dummy_all = [], []
        for mol in mol_sets["n2"]:
            ty = mols[mol]
            if len(ty.get(9, [])) == 2:
                nn_all.append(dist(ty[9][0], ty[9][1], box))
                if 15 in ty and ty[15]:
                    p1, p2, pd = ty[9][0], ty[9][1], ty[15][0]
                    mid = tuple((p1[1][k] + p1[2][k] * box[k]
                                 + p2[1][k] + p2[2][k] * box[k]) / 2.0
                                for k in range(3))
                    pd_unw = tuple(pd[1][k] + pd[2][k] * box[k]
                                   for k in range(3))
                    dummy_all.append(math.sqrt(sum(
                        (pd_unw[k] - mid[k]) ** 2 for k in range(3))))
        if nn_all:
            ok_nn = all(abs(d - 1.10) <= 0.001 for d in nn_all)
            checks.append(("N-N=1.10±0.001", ok_nn,
                           "min=%.5f max=%.5f" % (min(nn_all), max(nn_all))))
        else:
            checks.append(("N-N=1.10±0.001", reg["n_n2_init"] == 0,
                           "N/A：无 N2（锚点案例）" if reg["n_n2_init"] == 0
                           else "无 N2 分子（异常）"))
        if dummy_all:
            ok_dm = all(d < 0.01 for d in dummy_all)
            checks.append(("dummy中点<0.01", ok_dm,
                           "max=%.6f" % max(dummy_all)))
        else:
            checks.append(("dummy中点<0.01", reg["n_n2_init"] == 0,
                           "N/A：无 N2（锚点案例）" if reg["n_n2_init"] == 0
                           else "无 dummy（异常）"))
        # CO2 静态几何
        rco_all = []
        for mol in mol_sets["co2"]:
            ty = mols[mol]
            if 7 in ty and len(ty.get(8, [])) == 2:
                for oa in ty[8]:
                    rco_all.append(dist(ty[7][0], oa, box))
        if rco_all:
            ok_rc = all(abs(d - 1.16) <= 0.001 for d in rco_all)
            checks.append(("CO2 r_CO=1.16±0.001", ok_rc,
                           "min=%.5f max=%.5f" % (min(rco_all), max(rco_all))))
        else:
            checks.append(("CO2 r_CO=1.16±0.001", reg["n_co2_init"] == 0,
                           "N/A：无 CO2（锚点案例）" if reg["n_co2_init"] == 0
                           else "无 CO2 分子（异常）"))
        # 甲苯环键数（类型5 = ring C-C）
        ring_bonds = {}
        for bt, a1, a2 in bonds:
            if bt == 5 and a1 in atoms:
                ring_bonds.setdefault(atoms[a1][0], 0)
                ring_bonds[atoms[a1][0]] += 1
        tol_mols = [m for m in mol_sets["oil"]
                    if 10 in mols[m] or 11 in mols[m]]
        ring_ok = (len(tol_mols) > 0
                   and all(ring_bonds.get(m, 0) == 6 for m in tol_mols))
        ring_ok = ring_ok and all(len([a for a in mols[m].get(10, [])]
                                      + [a for a in mols[m].get(11, [])]) == 6
                                  for m in tol_mols)
        checks.append(("甲苯环: 6键+6环原子", ring_ok,
                       "TOL=%d 分子" % len(tol_mols)))
        case_ok = all(c[1] for c in checks)
        all_ok = all_ok and case_ok
        print("[%s] %s" % (cname, "PASS" if case_ok else "FAIL"))
        for name, ok, detail in checks:
            print("   %-28s %-5s %s" % (name, "PASS" if ok else "FAIL", detail))
    print("VERIFY_BUILD: %s" % ("PASS" if all_ok else "FAIL"))
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
