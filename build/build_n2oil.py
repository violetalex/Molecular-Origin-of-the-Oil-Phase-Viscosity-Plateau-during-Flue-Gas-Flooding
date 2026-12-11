#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_n2oil.py —— 构建均相 bulk 油+N2 的 data（检查 N2 减黏效应，审稿人2第3点）。

复用 build_visc_phase2 的放置逻辑，溶质换成 n2_mol()。
x_N2 口径 = 每油分子 N2 数（分子比）。
"""
import argparse
import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_system import (oil_mol, toluene_mol, n2_mol, System, write_data,
                          RHO_OIL_A3, OIL_COMP)

V_N2_A3 = 100.0  # N2 占位偏摩尔体积（NPT 收敛到真实值）


def oil_items(n_oil_total):
    fracs = {k: n_oil_total * OIL_COMP[k] for k in ("C5", "C10", "C16", "TOL")}
    counts = {k: int(math.floor(v)) for k, v in fracs.items()}
    rem = n_oil_total - sum(counts.values())
    order = sorted(fracs, key=lambda k: fracs[k] - counts[k], reverse=True)
    for i in range(rem):
        counts[order[i]] += 1
    return [(oil_mol(5), counts["C5"]), (oil_mol(10), counts["C10"]),
            (oil_mol(16), counts["C16"]), (toluene_mol(), counts["TOL"])]


def build(x_n2, n_oil, seed, out_dir):
    rng = np.random.default_rng(seed)
    n_n2 = int(round(x_n2 * n_oil))

    V_oil = n_oil / RHO_OIL_A3
    V_tot = V_oil + n_n2 * V_N2_A3
    L = V_tot ** (1.0 / 3.0)

    sys = System()
    cell = 3.0
    cells = {}

    def _key(x, y, z):
        return (int(x // cell), int(y // cell), int(z // cell))

    def _dist2(ax, ay, az, p):
        dx = ax - p[0]; dy = ay - p[1]; dz = az - p[2]
        dx -= L * round(dx / L); dy -= L * round(dy / L); dz -= L * round(dz / L)
        return dx*dx + dy*dy + dz*dz

    def _overlap(mol, cand, min_dist):
        if not cells:
            return False
        for at in mol.coords:
            ax, ay, az = cand[0]+at[0], cand[1]+at[1], cand[2]+at[2]
            cx, cy, cz = _key(ax, ay, az)
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    for dk in (-1, 0, 1):
                        for p in cells.get((cx+di, cy+dj, cz+dk), []):
                            if _dist2(ax, ay, az, p) < min_dist*min_dist:
                                return True
        return False

    def place(mol, c):
        sys.add_molecule(mol, c, rng)
        base = len(sys.coords) - len(mol.types)
        for at in sys.coords[base:]:
            cells.setdefault(_key(at[0], at[1], at[2]), []).append(at)

    # 网格填充油
    oitems = oil_items(n_oil)
    total = sum(n for _, n in oitems)
    margin = 3.0
    Lf = L - 2*margin
    s = max((Lf**3 / total)**(1/3), 2.5)
    n = max(1, int(round(Lf / s)))
    seq = []
    for mol, cnt in oitems:
        seq += [mol] * cnt
    rng.shuffle(seq)
    idx = [(i, j, k) for i in range(n) for j in range(n) for k in range(n)]
    rng.shuffle(idx)
    jit = 0.10 * s
    placed = 0
    for (i, j, k) in idx:
        if placed >= total:
            break
        mol = seq[placed]
        cx = margin + (i+0.5)*Lf/n + rng.uniform(-jit, jit)
        cy = margin + (j+0.5)*Lf/n + rng.uniform(-jit, jit)
        cz = margin + (k+0.5)*Lf/n + rng.uniform(-jit, jit)
        place(mol, np.array([cx, cy, cz]))
        placed += 1

    # 随机填充 N2
    nmol = n2_mol()
    for _ in range(n_n2):
        for _try in range(5000):
            c = np.array([rng.uniform(margin, L-margin),
                          rng.uniform(margin, L-margin),
                          rng.uniform(margin, L-margin)])
            if not _overlap(nmol, c, 2.0):
                break
        place(nmol, c)

    coords = np.asarray(sys.coords, dtype=float)
    coords = coords - L * np.floor(coords / L)
    sys.coords = [v.tolist() for v in coords]
    sys.images = [(0, 0, 0)] * len(sys.types)

    os.makedirs(out_dir, exist_ok=True)
    write_data(os.path.join(out_dir, "data.bulk"), L, L, 0.0, L, sys)
    print("[build] x_N2={:.2f} n_oil={} n_n2={} L={:.2f} atoms={}".format(
        x_n2, n_oil, n_n2, L, len(sys.types)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--x-n2", type=float, required=True)
    ap.add_argument("--n-oil", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1001)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    build(args.x_n2, args.n_oil, args.seed, args.out)


if __name__ == "__main__":
    main()
