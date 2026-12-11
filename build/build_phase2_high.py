#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_phase2_high.py —— 构建高 CO2 档位 (x_CO2=1.0/1.5/2.0/3.0) 的 bulk 油+CO2 data。

x_CO2 口径与 Phase 2 一致 = 每油分子 CO2 数（分子比）。
3 种子 (1001/2002/3003)；输出 cases/phase2_visc/data_<x>_<rep>.bulk
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_visc_phase2 as b

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "cases", "phase2_visc")

POINTS = [("x10", 1.0), ("x15", 1.5), ("x20", 2.0), ("x30", 3.0)]
SEEDS = [(1001, "r1"), (2002, "r2"), (3003, "r3")]

os.makedirs(OUT, exist_ok=True)
for name, xv in POINTS:
    for seed, rep in SEEDS:
        b.build(xv, 200, seed, OUT)              # 写 OUT/data.bulk
        src = os.path.join(OUT, "data.bulk")
        dst = os.path.join(OUT, "data_{}_{}.bulk".format(name, rep))
        os.replace(src, dst)
        print("[ok] {}_{} -> data_{}_{}.bulk".format(name, rep, name, rep))
print("ALL BUILT")
