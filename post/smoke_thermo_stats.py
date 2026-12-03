#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""smoke_thermo_stats.py —— 从冒烟日志提取 T/P/V 窗口统计（证据行用，冒烟级）

用法（WSL 内）:
  python3 /mnt/c/Users/Lenovo/Desktop/guozhonghouxulunw/sim/post/smoke_thermo_stats.py \
      <case_dir> log_smoke.lammps log_smoke_ext.lammps
"""
import statistics as st
import sys

case_dir = sys.argv[1]
logs = sys.argv[2:]

rows = []
for f in logs:
    with open("%s/%s" % (case_dir, f), encoding="utf-8", errors="replace") as fh:
        for line in fh:
            t = line.split()
            if len(t) == 8 and t[0].isdigit():
                try:
                    vals = tuple(map(float, t[:7]))
                except ValueError:
                    continue
                rows.append((f,) + vals)
# (f, step, temp, press, vol, lx, ly, lz)


def s(v):
    m = st.mean(v)
    sd = st.stdev(v) if len(v) > 1 else 0.0
    return (m, sd, min(v), max(v))


sels = [
    ("smoke 后30ps", [r for r in rows if r[0] == logs[0] and r[1] >= 10000]),
    ("ext 全部", [r for r in rows if r[0] == logs[1]]),
    ("合并 step>=30000", [r for r in rows if r[1] >= 30000]),
]
for label, sel in sels:
    if not sel:
        print("%s: 无样本" % label)
        continue
    T = s([r[2] for r in sel])
    P = s([r[3] for r in sel])
    V = s([r[4] for r in sel])
    Lz = s([r[7] for r in sel])
    print("%s n=%d T=%.1f+-%.1f [%.0f,%.0f] P=%.0f+-%.0f [%.0f,%.0f] "
          "V=%.0f+-%.0f Lz=%.2f+-%.2f"
          % (label, len(sel), T[0], T[1], T[2], T[3],
             P[0], P[1], P[2], P[3], V[0], V[1], Lz[0], Lz[1]))

done = 0
for f in logs:
    with open("%s/%s" % (case_dir, f), encoding="utf-8", errors="replace") as fh:
        done += sum("PHASE1_DONE" in l for l in fh)
print("PHASE1_DONE 标记: %d" % done)
print("thermo 行总数: %d" % len(rows))
