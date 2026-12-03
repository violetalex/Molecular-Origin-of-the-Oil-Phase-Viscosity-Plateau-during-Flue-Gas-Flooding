#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_wallgas_adsorption.py —— §3.6 矿物表面 CO2/N2 吸附选择性

读 cases/phase4_wallgas/{qtz,cal}_F15/{r1,r2}_gas.dump（LAMMPS custom dump，
变长原子数），分子代表原子：CO2=C(type 7，分子中心)、N2=dummy(type 15，分子中心)。

几何（build_system.py wall_gas 布局，实测自 data.*.wall_gas）：
  盒子 z = -80..160（真空 slab，SLAB_VOLFACTOR=3）；单壁在 z≈0..wall_top，
  气在壁上方 z≈wall_top..80，真空 z≈80..160。wall_top：石英 6.0 Å，方解石 3.3 Å。
  故：
    近壁区 = wall_top <= z < wall_top + NEAR_D（吸附层）
    体相区 = 25 <= z <= 55（气内部，远离壁面与气/真空界面 z≈80）

  富集比 S_ads = (近壁 CO2/N2) / (体相 CO2/N2)，>1 表示 CO2 相对 N2 优先吸附
  （矿物侧 CO2 选择性，M2 固相版）。

采样：只取 timestep >= TS_MIN 的帧（跳过 NVT 弛豫/真空膨胀瞬态，用后期平衡帧）。
纯 stdlib。输出 results/phase4_wallgas_adsorption.csv + 打印富集比。
"""
import os

ROOT = "/home/hajimi/lammps_projects/guozhong_3phase/cases/phase4_wallgas"
MINERALS = ["qtz_F15", "cal_F15"]
SEEDS = ["r1", "r2"]
WALL_TOP = {"qtz_F15": 6.0, "cal_F15": 3.3}   # 壁顶 z（实测自 data 文件）
NEAR_D = 9.0                # 近壁区：离壁顶 < 9 Å
BULK_Z = (25.0, 55.0)       # 体相区 z 范围（远离壁顶与气/真空界面）
TS_MIN = 1000000            # 只用 timestep >= 1e6 的平衡帧（后 50 万步）


def parse_dump(path):
    """解析 LAMMPS custom dump（id type x y z），返回 (ts_list, zc, zn)。"""
    ts_list, zc, zn = [], [], []
    state = None
    cur_ts = None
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
                cur_ts = int(s[0])
                ts_list.append(cur_ts)
                state = None
            elif state == "num":
                state = None
            elif state == "box":
                state = None
            elif state == "atoms":
                if cur_ts is not None and cur_ts >= TS_MIN:
                    typ = int(s[1]); z = float(s[4])
                    if typ == 7:
                        zc.append(z)          # CO2 C（分子中心）
                    elif typ == 15:
                        zn.append(z)          # N2 dummy（分子中心）
    return ts_list, zc, zn


def main():
    print(f"{'mineral':>10} {'seed':>4} {'nCO2':>6} {'nN2':>7} "
          f"{'near_CO2':>9} {'near_N2':>9} {'bulk_CO2':>9} {'bulk_N2':>9} "
          f"{'S_ads':>8}")
    out_rows = []
    for m in MINERALS:
        wt = WALL_TOP[m]
        for s in SEEDS:
            path = os.path.join(ROOT, m, f"{s}_gas.dump")
            if not os.path.exists(path):
                print(f"[missing] {m}/{s}")
                continue
            ts_list, zc, zn = parse_dump(path)
            if not zc or not zn:
                print(f"[empty] {m}/{s}")
                continue
            # 近壁（z in [wt, wt+NEAR_D)）与体相（z in BULK_Z）计数
            near_co2 = sum(1 for z in zc if wt <= z < wt + NEAR_D)
            near_n2 = sum(1 for z in zn if wt <= z < wt + NEAR_D)
            bulk_co2 = sum(1 for z in zc if BULK_Z[0] <= z <= BULK_Z[1])
            bulk_n2 = sum(1 for z in zn if BULK_Z[0] <= z <= BULK_Z[1])
            r_near = near_co2 / near_n2
            r_bulk = bulk_co2 / bulk_n2
            s_ads = r_near / r_bulk if r_bulk > 0 else float("nan")
            nco2 = len(zc); nn2 = len(zn)
            nframes = sum(1 for t in ts_list if t >= TS_MIN)
            print(f"{m:>10} {s:>4} {nco2:>6} {nn2:>7} "
                  f"{near_co2:>9} {near_n2:>9} {bulk_co2:>9} {bulk_n2:>9} "
                  f"{s_ads:>8.2f}  ({nframes} frames)")
            out_rows.append((m, s, nco2, nn2, near_co2, near_n2, bulk_co2,
                             bulk_n2, s_ads, nframes))

    out = "/home/hajimi/lammps_projects/guozhong_3phase/results/phase4_wallgas_adsorption.csv"
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        f.write("mineral,seed,nCO2,nN2,near_CO2,near_N2,bulk_CO2,bulk_N2,S_ads,nframes\n")
        for r in out_rows:
            f.write(",".join(str(x) for x in r) + "\n")
    print(f"\nsaved {out}")


if __name__ == "__main__":
    main()
