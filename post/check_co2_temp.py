#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""check_co2_temp.py —— 从 r1_final.data 速度算 CO2(7,8) 与 水(3,4,16) 温度"""
import os
from collections import defaultdict

ROOT = "/home/hajimi/lammps_projects/guozhong_3phase/cases/phase3_waterfilm"
PATH = os.path.join(ROOT, "bulk", "r1_final.data")

# TIP4P/2005 masses; M-site (16) massless, 但 data 里可能给极小质量
MASS = {1: 28.0855, 2: 15.9994, 3: 15.9994, 4: 1.008, 5: 14.027, 6: 15.035,
        7: 12.0107, 8: 15.9994, 9: 14.0067, 10: 13.019, 11: 12.011,
        12: 40.078, 13: 12.011, 14: 15.9994, 15: 1.0e-6, 16: 1.0e-6}

atypes = {}
vels = []
state = None
with open(PATH) as f:
    for line in f:
        s = line.split()
        if not s:
            continue
        ls = line.strip()
        if ls.startswith("Atoms"):
            state = "atoms"; continue
        if ls.startswith("Velocities"):
            state = "vel"; continue
        if ls.startswith("Masses"):
            state = "mass"; continue
        if not s or not s[0].isdigit():
            state = None
            continue
        if state == "atoms":
            if len(s) >= 6:
                atypes[int(s[0])] = int(s[2])
        elif state == "vel":
            if len(s) >= 4:
                vels.append((int(s[0]), float(s[1]), float(s[2]), float(s[3])))

# LAMMPS real units: v in A/fs? No — write_data velocities are A/ps in LAMMPS real?
# Actually LAMMPS real velocity units = A/fs. But write_data writes vx in A/fs.
# Temp per atom: KE = 0.5 m v^2, T = (2/3N k_B) sum KE.
# real units: m in g/mol, v in A/fs, k_B = 0.001987207 kcal/mol/K.
# KE (kcal/mol) = 0.5 * m(g/mol) * (v A/fs)^2 * 1.0e-4 * 239.0 ...
# Standard LAMMPS real conversion: KE = 0.5*m*v^2 with m[g/mol], v[A/fs],
#   1 (g/mol)(A/fs)^2 = 239.005 kcal/mol.
F = 239.0057  # (g/mol)*(A/fs)^2 -> kcal/mol
kb = 0.001987207  # kcal/mol/K

ke = defaultdict(float); cnt = defaultdict(int)
for aid, vx, vy, vz in vels:
    t = atypes.get(aid)
    if t is None:
        continue
    m = MASS.get(t, 1.0)
    ke[t] += 0.5 * m * (vx * vx + vy * vy + vz * vz) * F
    cnt[t] += 1

print("type   n_atoms   T (K)")
for t in sorted(cnt):
    dof = 3 * cnt[t]  # translational
    T = 2.0 * ke[t] / (dof * kb)
    print(f"  {t:>2}   {cnt[t]:>6}   {T:8.1f}")

# grouped
co2_ke = sum(ke[t] for t in (7, 8)); co2_n = sum(cnt[t] for t in (7, 8))
wat_ke = sum(ke[t] for t in (3, 4, 16)); wat_n = sum(cnt[t] for t in (3, 4, 16))
T_co2 = 2.0 * co2_ke / (3 * co2_n * kb)
T_wat = 2.0 * wat_ke / (3 * wat_n * kb)
print(f"\nCO2 (7,8): T = {T_co2:.1f} K   ({co2_n} atoms)")
print(f"water (3,4,16): T = {T_wat:.1f} K   ({wat_n} atoms)")
