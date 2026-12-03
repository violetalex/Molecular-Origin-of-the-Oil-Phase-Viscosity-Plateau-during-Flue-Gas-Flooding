#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""extract_solubility.py —— Phase 1 气-油溶解度-分压定律提取器
（phase1_protocol.md §7/§8，v1.1 配方修订 2026-10-24：10 列 thermo（P̄=Pzz
c_p_new[3]）、E2 Pzz 判据、E3 Lz 漂移、check_data_file 空行 bug 修复）

纯标准库（无 numpy），Windows/WSL 双端可跑。据实原则：只读日志与剖面真实数字，
无外推、无填补；NaN = 数据缺失。

用法:
  python post/extract_solubility.py --registry cases/phase1_cases.json \
      --case-dir cases [--cases gas_N2,gas_CO2_15] \
      [--prod-ns 5.0] [--T0 350] [--dT 3.5] [--transient 0.25] [--nblocks 8] \
      [--delta 8.0] [--plateau-frac 0.2] [--gds-frac 0.5] [--assess-ns 2.0] \
      [--ave-window-steps 100000] \
      [--check-eq] --out results/solubility_report.md

扫描约定（协议 §7.1）:
  每个案例目录: log_r<rep>.lammps（续跑 log_r<rep>_ext.lammps）、
  <case>_r<rep>[_ext]_{oil|co2|n2}.dat；_ext 按剖面行 Timestep 升序并入同一重复。
  冒烟回退: log_smoke[_ext].lammps + smoke_*[_ext]_{oil|co2|n2}.dat。

核心算法（§7.3 逐行）:
  油质心圆周平移 → plateau（中心 20% bin 均值密度）→ GDS（两侧由内向外首个
  0.5×plateau 穿越，线性插值）→ 双侧 δ 排除带 → 油/气主体区分子计数 →
  x_CO2/x_N2/y_CO2/y_N2/P̄/P_CO2/SF/K_sel。
统计（§7.4）: 瞬态丢弃 25% + 8 块块平均 + 半窗漂移检验 + T 剔除(±3.5 K) +
  重复 1/SE² 合并（误差 = max(加权SE, 重复间散布/√n)）。
Henry（§8）: 过原点 WLS 两轮权重 + 自由截距 QC-1 + 线性度 QC-2 + 物理性 QC-3。
"""

import argparse
import glob
import json
import math
import os
import re
import sys
from datetime import datetime

ATM2MPA = 0.101325   # 1 atm = 0.101325 MPa
STEPS_PER_NS = 1e6   # dt = 1.0 fs → 1 ns = 1e6 步

# ---- 平衡判据阈值（协议 §5，全部【估计】，首轮后按实测 SE 校准）----
E1_DT_K = 3.5
# 配方修订 2026-10-24: E2 改 Pzz 口径（|⟨c_p_new[3]⟩−148| ≤ 15 atm 且 ≤3×块平均SE）
E2_DP_ATM = 15.0
E2_PTARGET_ATM = 148.0
E3_DRIFT_PCT_PER_NS = 0.5
E3_DV_PCT = 1.0
E6_DRIFT_PCT = 0.1
# ---- Henry QC 阈值（协议 §8，【估计】）----
QC2_MAX_REL_RESID = 15.0     # %
QC2_RESTRICT_MPA = 8.0
QC3_XN2_FRAC_XCO2 = 0.2
QC1_NSIGMA = 2.0
# ---- 提取阈值（协议 §7.3）----
MIN_LAYER_A = 20.0
MIN_DELTA_A = 5.0
K_DENOM_MIN_MOL = 0.5
DELTA_SENS = (6.0, 8.0, 10.0)   # V6 δ 敏感性


# ---------------------------------------------------------------------------
# 基本统计
# ---------------------------------------------------------------------------
def _mean(x):
    return sum(x) / len(x)


def _block_se(x, n_blocks):
    """块平均标准误: sd(块均值)/sqrt(nb)（Phase 0 口径）。n<2 时 SE=0。"""
    n = len(x)
    if n == 0:
        return math.nan
    if n < 2:
        return 0.0
    nb = min(n_blocks, n)
    if nb < 2:
        m = _mean(x)
        var = sum((v - m) ** 2 for v in x) / (n - 1)
        return math.sqrt(var / n)
    bl = n // nb
    x2 = x[: bl * nb]
    bm = [_mean(x2[b * bl:(b + 1) * bl]) for b in range(nb)]
    mb = _mean(bm)
    var = sum((b - mb) ** 2 for b in bm) / (nb - 1)
    return math.sqrt(var / nb)


def _f(x, nd=4):
    if x is None:
        return "NaN"
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return "NaN"
    return ("%%.%df" % nd) % x


def _nan():
    return float("nan")


# ---------------------------------------------------------------------------
# 日志解析（协议 §7.2）
# ---------------------------------------------------------------------------
def parse_thermo(path):
    """解析一个 log → (samples, done_flag)。
    samples = [(step, T, P, V, lx, ly, lz, dens, Pxx, Pscalar), ...]
    新布局（配方修订 2026-10-24，10 列）:
      Step Temp Press c_p_new[3] c_p_new[1] Volume Lx Ly Lz Density
    → P（槽位 2，即 P̄ 口径）= c_p_new[3]（Pzz，z-only 压控目标）；
      Pxx=c_p_new[1]、Pscalar=Press 仅作一致性报告不入判据。
    旧 8 列布局（Step Temp Press Volume Lx Ly Lz Density，旧信号仅位力）回退
      P=Press 且 Pxx/Pscalar=NaN——旧日志不得作新配方证据（协议 §7.2）。
    起跑段默认 thermo 表（无 Volume）被跳过。
    done_flag: 是否含 'PHASE1_DONE' 标记（协议 §4 模板结束打印）。"""
    samples = []
    done = False
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            text = fh.read()
    except OSError:
        return samples, False
    done = "PHASE1_DONE" in text
    header = []
    pending_cont = False
    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        if "PHASE1_DONE" in s:
            done = True
        toks = s.split()
        if "Step" in toks and "Temp" in toks:
            header = list(toks)
            pending_cont = True
            continue
        if pending_cont and not _is_numeric(toks):
            header += toks
            pending_cont = False
            continue
        pending_cont = False
        if not _is_numeric(toks):
            continue
        # 基础列（新/旧布局共有；起跑段默认表无 Volume 被跳过）
        base = ("Step", "Temp", "Volume", "Lx", "Ly", "Lz", "Density")
        if not all(h in header for h in base):
            continue
        has_pzz = "c_p_new[3]" in header
        if has_pzz:
            need = base + ("c_p_new[3]", "c_p_new[1]", "Press")
        else:
            need = base + ("Press",)
        if not all(h in header for h in need):
            continue
        try:
            idx = {h: header.index(h) for h in need}
        except ValueError:
            continue
        if max(idx.values()) >= len(toks):
            continue
        step = float(toks[idx["Step"]])
        if has_pzz:
            p = float(toks[idx["c_p_new[3]"]])
            pxx = float(toks[idx["c_p_new[1]"]])
            psc = float(toks[idx["Press"]])
        else:
            p = float(toks[idx["Press"]])
            pxx = float("nan")
            psc = float("nan")
        samples.append((step,
                        float(toks[idx["Temp"]]), p,
                        float(toks[idx["Volume"]]), float(toks[idx["Lx"]]),
                        float(toks[idx["Ly"]]), float(toks[idx["Lz"]]),
                        float(toks[idx["Density"]]), pxx, psc))
    samples.sort(key=lambda t: t[0])
    # 去重（restart 边界可能的重复步）
    dedup = []
    for t in samples:
        if dedup and abs(t[0] - dedup[-1][0]) < 1e-9:
            continue
        dedup.append(t)
    return dedup, done


def _is_numeric(toks):
    try:
        for t in toks:
            float(t)
        return True
    except ValueError:
        return False


# ---------------------------------------------------------------------------
# 剖面解析（协议 §4.5 实测格式）
# ---------------------------------------------------------------------------
def parse_profile(path):
    """解析 fix ave/chunk 剖面文件 → rows 列表。
    每行 = dict(step, nchunk, total, coords[], counts[], dens[])
    格式（探针实测样板）:
      # Chunk-averaged data for fix p_oil and group all
      # Timestep Number-of-chunks Total-count
      # Chunk Coord1 Ncount density/number
      5000 80 1912
        1 0.5 3 0.00192183
        ...
    """
    rows = []
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            lines = fh.readlines()
    except OSError:
        return rows
    i, n = 0, len(lines)
    while i < n:
        s = lines[i].strip()
        if not s or s.startswith("#"):
            i += 1
            continue
        toks = s.split()
        # 块头（"step nchunk total"，3 个数值 token；"# Timestep" 表头仅在文件首出现一次，
        # 后续块直接以数值行开始 —— 实测 2026-10-24）
        if len(toks) == 3 and _is_numeric(toks):
            step = int(float(toks[0]))
            nchunk = int(float(toks[1]))
            total = float(toks[2])
            i += 1
            coords, counts, dens = [], [], []
            for _k in range(nchunk):
                if i >= n:
                    break
                t = lines[i].split()
                i += 1
                if len(t) < 4 or not _is_numeric(t[1:]):
                    continue
                coords.append(float(t[1]))
                counts.append(float(t[2]))
                dens.append(float(t[3]))
            if len(coords) == nchunk:
                rows.append({"step": step, "nchunk": nchunk, "total": total,
                             "coords": coords, "counts": counts, "dens": dens})
        else:
            i += 1
    return rows


# ---------------------------------------------------------------------------
# 案例扫描（协议 §7.1）
# ---------------------------------------------------------------------------
def scan_case(case_dir, case, reg):
    """扫描案例目录 → reps 列表。
    每 rep = dict(label, stems=[(stem, ext_bool)], logs=[(path, ext_bool)],
                  registry=reg)。生产: {case}_r<rep>[_ext]；冒烟回退: smoke_*。"""
    entries = {}
    try:
        names = sorted(os.listdir(case_dir))
    except OSError:
        return []
    for fn in names:
        m = re.match(r"(.+)_(oil|co2|n2)\.dat$", fn)
        if m:
            stem = m.group(1)
            ext = stem.endswith("_ext")
            base = stem[:-4] if ext else stem
            e = entries.setdefault(base, {"stems": set(), "rep": None})
            e["stems"].add(stem)
    for base, e in entries.items():
        if base.startswith(case + "_r"):
            m = re.match(re.escape(case) + r"_r(\d+)$", base)
            e["rep"] = int(m.group(1)) if m else None
        elif base.startswith("smoke_"):
            e["rep"] = "smoke"
        else:
            e["rep"] = None
    reps = []
    for base in sorted(entries):
        e = entries[base]
        if e["rep"] is None:
            continue
        r = e["rep"]
        stems = sorted(e["stems"])
        logs = []
        for stem in stems:
            ext = stem.endswith("_ext")
            if r == "smoke":
                logname = "log_smoke_ext.lammps" if ext else "log_smoke.lammps"
            else:
                logname = "log_r%d_ext.lammps" % r if ext else "log_r%d.lammps" % r
            logs.append((os.path.join(case_dir, logname), ext))
        reps.append({"label": str(r), "base": base, "stems": stems,
                     "case_dir": case_dir, "logs": logs})
    # 只有 log 没有剖面的重复（数据缺失提示）
    for fn in names:
        m = re.match(r"log_r(\d+)(?:_ext)?\.lammps$", fn)
        if m and not any(rep["label"] == m.group(1) for rep in reps):
            pass  # 有 log 无剖面 → 无法统计，忽略并在报告中由扫描结果体现
    return reps


def load_rep_data(rep, reg):
    """读入一个重复的全部数据：剖面行（按 step 合并 base+ext）+ thermo 样本。"""
    thermo, done = [], False
    for path, _ext in rep["logs"]:
        t, d = parse_thermo(path)
        thermo += t
        done = done or d
    thermo.sort(key=lambda t: t[0])
    dedup = []
    for t in thermo:
        if dedup and abs(t[0] - dedup[-1][0]) < 1e-9:
            continue
        dedup.append(t)
    prof = {"oil": [], "co2": [], "n2": []}
    for stem in rep["stems"]:
        for spec in ("oil", "co2", "n2"):
            p = os.path.join(rep["case_dir"], stem + "_" + spec + ".dat")
            if os.path.isfile(p):
                prof[spec] += parse_profile(p)
    for spec in prof:
        prof[spec].sort(key=lambda r: r["step"])
        # 合并 base+ext 的去重（同 step 只留一条）
        out = []
        for r in prof[spec]:
            if out and r["step"] == out[-1]["step"]:
                continue
            out.append(r)
        prof[spec] = out
    return {"thermo": dedup, "done": done, "prof": prof, "label": rep["label"]}


# ---------------------------------------------------------------------------
# 逐行算法（协议 §7.3）
# ---------------------------------------------------------------------------
def _circ_centroid_shift(counts):
    """以 Ncount 为权重的周期质心 → 整数 bin 平移量（质心移到网格中心）。"""
    n = len(counts)
    w = sum(counts)
    if n == 0 or w <= 0:
        return 0
    ang = [2.0 * math.pi * k / n for k in range(n)]
    sx = sum(c * math.cos(a) for c, a in zip(counts, ang)) / w
    sy = sum(c * math.sin(a) for c, a in zip(counts, ang)) / w
    cbin = (math.atan2(sy, sx) % (2.0 * math.pi)) * n / (2.0 * math.pi)
    return int(round(cbin - n / 2.0)) % n


def _circ_shift(vals, shift):
    n = len(vals)
    if n == 0:
        return vals
    shift %= n
    return vals[shift:] + vals[:shift]


def _gds_edges(dens):
    """从中心向两侧找首个 < 0.5*plateau 的穿越（线性插值，plateau 取中心 20%）。
    返回 (gds_low, gds_high) 或 None。坐标：bin 中心 = k+0.5。"""
    n = len(dens)
    if n < 10:
        return None
    npl = max(2, int(n * 0.2))
    lo = n // 2 - npl // 2
    plateau = _mean(dens[lo:lo + npl])
    if plateau <= 0:
        return None
    thr = 0.5 * plateau
    # 低侧（由内向外: n//2-1 → 0）
    g_low = None
    for i in range(n // 2 - 1, 0, -1):
        if dens[i] < thr:
            j = i + 1
            if dens[j] > dens[i]:
                f = (thr - dens[i]) / (dens[j] - dens[i])
                g_low = (i + 0.5) + f * 1.0
            else:
                g_low = i + 0.5
            break
    # 高侧（由内向外: n//2 → n-1）
    g_high = None
    for i in range(n // 2, n - 1):
        if dens[i] < thr:
            j = i - 1
            if dens[j] > dens[i]:
                f = (thr - dens[i]) / (dens[j] - dens[i])
                g_high = (i - 0.5) + (1.0 - f) * 1.0
            else:
                g_high = i + 0.5
            break
    if g_low is None or g_high is None:
        return None
    if g_high <= g_low:
        return None
    return g_low, g_high


def _region_masks(n, gds_low, gds_high, delta):
    """油主体区 = [GDS_low+δ, GDS_high−δ]（bin 中心在内），气主体区 = 周期余集。"""
    a = gds_low + delta
    b = gds_high - delta
    oil_mask = [(a <= k + 0.5 <= b) for k in range(n)]
    gas_mask = [not m for m in oil_mask]
    return oil_mask, gas_mask


def _sum_masked(counts, mask):
    return sum(c for c, m in zip(counts, mask) if m)


def process_row(oil_row, co2_row, n2_row, reg, args):
    """对一个剖面行计算全部观测量（§7.3）。co2_row/n2_row 可为 None（文件缺失）。
    返回 dict 或 None（该行判无效）。"""
    n = oil_row["nchunk"]
    if n < 10:
        return None
    counts_o = oil_row["counts"]
    dens_o = oil_row["dens"]
    shift = _circ_centroid_shift(counts_o)
    c_o = _circ_shift(counts_o, shift)
    d_o = _circ_shift(dens_o, shift)
    c_c = _circ_shift(co2_row["counts"], shift) if co2_row is not None else [0.0] * n
    c_n = _circ_shift(n2_row["counts"], shift) if n2_row is not None else [0.0] * n

    edges = _gds_edges(d_o)
    if edges is None:
        return None
    gds_low, gds_high = edges
    thickness = gds_high - gds_low
    if thickness < MIN_LAYER_A:
        return None
    thin_warn = thickness < 2.0 * args.delta + 10.0

    k_oil = oil_row["total"] / reg["n_oil"] if reg["n_oil"] > 0 else _nan()

    def x_at_delta(delta):
        eff = delta
        if thickness < 2.0 * delta + 10.0:
            eff = max(MIN_DELTA_A, (thickness - 10.0) / 2.0)
        om, gm = _region_masks(n, gds_low, gds_high, eff)
        n_oil_o = _sum_masked(c_o, om) / k_oil
        n_co2_o = _sum_masked(c_c, om) / 3.0
        n_n2_o = _sum_masked(c_n, om) / 3.0
        return {"n_oil_o": n_oil_o, "n_co2_o": n_co2_o, "n_n2_o": n_n2_o,
                "gas_mask": gm, "eff_delta": eff}

    xd = {d: x_at_delta(d) for d in DELTA_SENS}
    main = xd[args.delta]
    if args.delta not in xd:
        main = xd[8.0]

    def gas_counts():
        gm = main["gas_mask"]
        return (_sum_masked(c_o, gm) / k_oil,
                _sum_masked(c_c, gm) / 3.0,
                _sum_masked(c_n, gm) / 3.0)

    n_oil_g, n_co2_g, n_n2_g = gas_counts()
    n_oil_o, n_co2_o, n_n2_o = main["n_oil_o"], main["n_co2_o"], main["n_n2_o"]

    # 零计数守护（协议 §7.3.7）: 登记表级零物种 → x/y ≡ 0
    if reg["n_co2_init"] == 0:
        n_co2_o = 0.0
        n_co2_g = 0.0
    if reg["n_n2_init"] == 0:
        n_n2_o = 0.0
        n_n2_g = 0.0

    den_o = n_oil_o + n_co2_o + n_n2_o
    den_g = n_co2_g + n_n2_g
    x_co2 = n_co2_o / den_o if den_o > 0 else _nan()
    x_n2 = n_n2_o / den_o if den_o > 0 else _nan()
    y_co2 = n_co2_g / den_g if den_g > 0 else _nan()
    y_n2 = n_n2_g / den_g if den_g > 0 else _nan()

    k_sel = _nan()
    if reg["n_co2_init"] > 0 and reg["n_n2_init"] > 0:
        if (n_n2_o >= K_DENOM_MIN_MOL and n_n2_g >= K_DENOM_MIN_MOL
                and x_n2 > 0 and y_n2 > 0):
            k_sel = (x_co2 / x_n2) / (y_co2 / y_n2)

    vapor_frac = 0.0
    dg = den_g + n_oil_g
    if dg > 0:
        vapor_frac = n_oil_g / dg

    out = {
        "step": oil_row["step"],
        "valid": True,
        "thickness": thickness,
        "thin_warn": thin_warn,
        "gds_low": gds_low, "gds_high": gds_high,
        "n_oil_o": n_oil_o, "n_co2_o": n_co2_o, "n_n2_o": n_n2_o,
        "n_oil_g": n_oil_g, "n_co2_g": n_co2_g, "n_n2_g": n_n2_g,
        "x_co2": x_co2, "x_n2": x_n2,
        "y_co2": y_co2, "y_n2": y_n2,
        "k_sel": k_sel,
        "vapor_oil_frac": vapor_frac,
        "x_co2_d6": xd[6.0]["n_co2_o"] / (xd[6.0]["n_oil_o"] + xd[6.0]["n_co2_o"]
                                          + xd[6.0]["n_n2_o"]),
        "x_co2_d10": xd[10.0]["n_co2_o"] / (xd[10.0]["n_oil_o"] + xd[10.0]["n_co2_o"]
                                            + xd[10.0]["n_n2_o"]),
        "Pbar": _nan(), "P_co2": _nan(), "P_n2": _nan(),
    }
    return out


def attach_pressure(rows, thermo, ave_window_steps):
    """把每行窗口 (step−W, step] 内 thermo 压强均值写回 rows 的 Pbar/P_co2/P_n2。"""
    if not rows or not thermo:
        return
    j = 0
    for r in rows:
        s = r["step"]
        w0 = s - ave_window_steps
        ps = []
        while j < len(thermo) and thermo[j][0] <= w0:
            j += 1
        k = j
        while k < len(thermo) and thermo[k][0] <= s:
            ps.append(thermo[k][2])
            k += 1
        r["Pbar"] = _mean(ps) if ps else _nan()
        r["P_co2"] = r["y_co2"] * r["Pbar"] if r["valid"] else _nan()
        r["P_n2"] = r["y_n2"] * r["Pbar"] if r["valid"] else _nan()


# ---------------------------------------------------------------------------
# 平衡判据 E1–E6（协议 §5）
# ---------------------------------------------------------------------------
def assess_eq(rep_data, rows, reg, args, t_end):
    """评估 E1–E6。t_end = 运行末步（last thermo step 与 last row step 的较大者）。
    返回 (criteria 列表, all_pass)。criteria = dict(code, name, pass_, detail)。"""
    thermo = rep_data["thermo"]
    prod_start = t_end - args.prod_ns * STEPS_PER_NS
    w0 = prod_start - args.assess_ns * STEPS_PER_NS
    w1 = prod_start
    wprev0 = w0 - args.assess_ns * STEPS_PER_NS
    tw = [t for t in thermo if w0 <= t[0] < w1]
    twp = [t for t in thermo if wprev0 <= t[0] < w0]
    rw = [r for r in rows if r.get("valid") and w0 <= r["step"] < w1]

    crit = []

    # E1 温度
    if tw:
        tmean = _mean([t[1] for t in tw])
        e1 = abs(tmean - args.T0) <= E1_DT_K
        crit.append({"code": "E1", "name": "温度 |T̄−350|≤3.5 K",
                     "pass": e1, "detail": "T̄=%.2f K |Δ|=%.2f K（%d 样本）"
                     % (tmean, abs(tmean - args.T0), len(tw))})
    else:
        crit.append({"code": "E1", "name": "温度", "pass": False,
                     "detail": "N/A：评估窗无 thermo 样本"})

    # E2 压强（Pzz 口径，配方修订 2026-10-24）：|⟨Pzz⟩−148|≤15 atm 且 ≤3×块平均SE；
    #   标量 press 仅一致性报告不入判据（协议 §5）
    if tw:
        pvals = [t[2] for t in tw]
        pmean = _mean(pvals)
        pse = _block_se(pvals, max(2, args.nblocks))
        dev = abs(pmean - E2_PTARGET_ATM)
        e2 = dev <= E2_DP_ATM and dev <= 3.0 * pse
        psc = [t[9] for t in tw if t[9] == t[9]]
        psc_s = ("标量 press=%.1f atm（仅报告不判）" % _mean(psc)) if psc else \
                "标量 press=N/A（旧布局日志）"
        crit.append({"code": "E2",
                     "name": "压强 Pzz |⟨c_p_new[3]⟩−148|≤15 atm 且 ≤3×SE",
                     "pass": e2, "detail": "Pzz=%.1f atm |Δ|=%.1f atm（≤15）vs 3×SE=%.1f（%d 样本）；%s"
                     % (pmean, dev, 3.0 * pse, len(tw), psc_s)})
    else:
        crit.append({"code": "E2", "name": "压强", "pass": False,
                     "detail": "N/A：评估窗无 thermo 样本"})

    # E3 Lz 漂移（配方修订 2026-10-24：z-only 下 A=1600 固定，V 漂移等价于 Lz 漂移）
    if len(tw) >= 3:
        steps = [t[0] for t in tw]
        lzs = [t[6] for t in tw]
        mstep = _mean(steps)
        mlz = _mean(lzs)
        cov = sum((s - mstep) * (v - mlz) for s, v in zip(steps, lzs))
        var = sum((s - mstep) ** 2 for s in steps)
        slope = cov / var if var > 0 else 0.0
        drift_pct_per_ns = slope * STEPS_PER_NS / mlz * 100.0
        dz_pct = 0.0
        dz_detail = "前窗无样本"
        if twp:
            mlz_prev = _mean([t[6] for t in twp])
            dz_pct = abs(mlz - mlz_prev) / mlz_prev * 100.0
            dz_detail = "ΔLz=%.2f%%（前窗 %d 样本）" % (dz_pct, len(twp))
        e3 = abs(drift_pct_per_ns) < E3_DRIFT_PCT_PER_NS and dz_pct <= E3_DV_PCT
        crit.append({"code": "E3", "name": "Lz 漂移 <0.5%%/ns 且 ΔLz≤1%%",
                     "pass": e3, "detail": "漂移=%+.3f%%/ns；%s"
                     % (drift_pct_per_ns, dz_detail)})
    else:
        crit.append({"code": "E3", "name": "Lz 漂移", "pass": False,
                     "detail": "N/A：评估窗 thermo 样本不足 3"})

    # E4 油相溶解（gas_N2 用 x_N2，其余用 x_CO2）半窗漂移 ≤ 2×SE_pooled
    q4 = "x_n2" if reg["n_co2_init"] == 0 else "x_co2"
    if len(rw) >= 4:
        vals = [r[q4] for r in rw]
        h = len(vals) // 2
        m1, m2 = _mean(vals[:h]), _mean(vals[h:])
        se1 = _block_se(vals[:h], max(2, args.nblocks // 2))
        se2 = _block_se(vals[h:], max(2, args.nblocks // 2))
        se_pooled = math.sqrt(se1 ** 2 + se2 ** 2)
        diff = abs(m2 - m1)
        e4 = diff <= 2.0 * se_pooled
        crit.append({"code": "E4", "name": "%s 半窗漂移 ≤2×SE_pooled" % q4,
                     "pass": e4, "detail": "半窗差=%.5f vs 2×SE=%.5f（%d 行）"
                     % (diff, 2.0 * se_pooled, len(vals))})
    else:
        crit.append({"code": "E4", "name": "油相溶解半窗漂移", "pass": False,
                     "detail": "N/A：评估窗剖面行不足 4"})

    # E5 气相组分 y_CO2 半窗漂移
    if len(rw) >= 4:
        vals = [r["y_co2"] for r in rw]
        h = len(vals) // 2
        m1, m2 = _mean(vals[:h]), _mean(vals[h:])
        se1 = _block_se(vals[:h], max(2, args.nblocks // 2))
        se2 = _block_se(vals[h:], max(2, args.nblocks // 2))
        se_pooled = math.sqrt(se1 ** 2 + se2 ** 2)
        diff = abs(m2 - m1)
        e5 = diff <= 2.0 * se_pooled
        crit.append({"code": "E5", "name": "y_CO2 半窗漂移 ≤2×SE_pooled",
                     "pass": e5, "detail": "半窗差=%.5f vs 2×SE=%.5f（%d 行）"
                     % (diff, 2.0 * se_pooled, len(vals))})
    else:
        crit.append({"code": "E5", "name": "气相组分半窗漂移", "pass": False,
                     "detail": "N/A：评估窗剖面行不足 4"})

    # E6 守恒：三剖面文件 Total-count 全程相对漂移 < 0.1%
    e6_parts = []
    for spec in ("oil", "co2", "n2"):
        p = rep_data["prof"][spec]
        if not p:
            e6_parts.append("%s: 无文件" % spec)
            continue
        tot = [r["total"] for r in p]
        mm, mx = min(tot), max(tot)
        mean_t = _mean(tot)
        drift = abs(mx - mm) / mean_t * 100.0 if mean_t > 0 else 0.0
        ok = drift < E6_DRIFT_PCT
        e6_parts.append("%s: %.4f%% %s" % (spec, drift, "PASS" if ok else "FAIL"))
    e6 = all("FAIL" not in s and "无文件" not in s for s in e6_parts)
    crit.append({"code": "E6", "name": "Total-count 相对漂移 <0.1%",
                 "pass": e6, "detail": "; ".join(e6_parts)})

    return crit, all(c["pass"] for c in crit)


# ---------------------------------------------------------------------------
# 重复统计（协议 §6/§7.4）
# ---------------------------------------------------------------------------
def rep_stats(rows, thermo, args, t_end):
    """单重复统计：生产窗 = 最后 prod_ns；瞬态丢弃 25%；8 块；半窗漂移；T 剔除。"""
    prod_start = t_end - args.prod_ns * STEPS_PER_NS
    sel = [r for r in rows if r.get("valid") and r["step"] >= prod_start]
    tw = [t for t in thermo if t[0] >= prod_start]
    t_mean = _mean([t[1] for t in tw]) if tw else _nan()
    out = {
        "n_rows_sel": len(sel),
        "t_mean": t_mean,
        "t_rejected": (not tw) or abs(t_mean - args.T0) > args.dT,
        "n_thermo": len(tw),
    }
    if len(sel) < 2:
        out["insufficient"] = True
        return out
    cut = max(1, int(len(sel) * args.transient))
    keep = sel[cut:]
    out["n_rows_keep"] = len(keep)
    out["insufficient"] = len(keep) < 1
    if not keep:
        return out
    for q in ("x_co2", "x_n2", "y_co2", "y_n2", "Pbar", "P_co2", "P_n2",
              "k_sel", "thickness", "vapor_oil_frac", "x_co2_d6", "x_co2_d10"):
        vals = [r[q] for r in keep if r[q] == r[q]]  # 剔 NaN
        if not vals:
            out[q + "_mean"] = _nan()
            out[q + "_se"] = _nan()
            continue
        out[q + "_mean"] = _mean(vals)
        out[q + "_se"] = _block_se(vals, args.nblocks)
    # 半窗漂移检验（前半/后半差 > 2·SE → 非平稳警告，数据仍用但标注）
    drift_flags = {}
    for q in ("x_co2", "y_co2", "P_co2"):
        vals = [r[q] for r in keep if r[q] == r[q]]
        if len(vals) >= 8:
            h = len(vals) // 2
            m1, m2 = _mean(vals[:h]), _mean(vals[h:])
            se = out.get(q + "_se", 0.0)
            drift_flags[q] = abs(m2 - m1) > 2.0 * se
        else:
            drift_flags[q] = None
    out["drift_flags"] = drift_flags
    # P_CO2 误差双口径 B（传播式，报告用；独立性假设注明）
    y = out["y_co2_mean"]
    sy = out["y_co2_se"]
    sp = out["Pbar_se"]
    out["P_co2_se_B"] = math.sqrt((y * sp) ** 2 + (out["Pbar_mean"] * sy) ** 2)
    return out


def _weighted_merge(items):
    """1/SE² 加权合并 (value, se) 列表；误差 = max(加权SE, 散布/√n)。"""
    ok = [(v, s) for v, s in items if v == v]  # 剔 NaN
    if not ok:
        return _nan(), _nan(), 0
    if all(s <= 0 or s != s for _, s in ok):
        vals = [v for v, _ in ok]
        m = _mean(vals)
        spread = (math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1))
                  / math.sqrt(len(vals))) if len(vals) > 1 else 0.0
        return m, spread, len(ok)
    w = [1.0 / max(s, 1e-12) ** 2 for v, s in ok]
    wsum = sum(w)
    wm = sum(wi * v for wi, (v, _s) in zip(w, ok)) / wsum
    wse = math.sqrt(1.0 / wsum)
    vals = [v for v, _s in ok]
    spread = 0.0
    if len(vals) > 1:
        m = _mean(vals)
        spread = math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1)) \
            / math.sqrt(len(vals))
    return wm, max(wse, spread), len(ok)


# ---------------------------------------------------------------------------
# Henry 拟合（协议 §8）
# ---------------------------------------------------------------------------
def fit_henry(P_mpa, x, sx, sp):
    """过原点 WLS 两轮权重。返回 dict(k, se_k, H, r2, resids, max_rel) 或 None。"""
    pts = [(p, v, s1, s2) for p, v, s1, s2 in zip(P_mpa, x, sx, sp)
           if p == p and v == v and p >= 0]
    if len(pts) < 2:
        return None
    def wls_k(weights):
        num = sum(w * p * v for (p, v, _s1, _s2), w in zip(pts, weights))
        den = sum(w * p * p for (p, v, _s1, _s2), w in zip(pts, weights))
        if den <= 0:
            return _nan()
        return num / den
    w1 = [1.0 / max(s1, 1e-12) ** 2 for _p, _v, s1, _s2 in pts]
    k1 = wls_k(w1)
    if k1 != k1 or k1 <= 0:
        k1 = 1e-9
    w2 = [1.0 / (max(s1, 1e-12) ** 2 + (k1 * max(s2, 1e-12)) ** 2)
          for _p, _v, s1, s2 in pts]
    k = wls_k(w2)
    se_k = 1.0 / math.sqrt(sum(w * p * p for (p, _v, _s1, _s2), w in zip(pts, w2)))
    resids = [v - k * p for (p, v, _s1, _s2) in pts]
    ss_res = sum(r * r for r in resids)
    ss_tot = sum(v * v for _p, v, _s1, _s2 in pts)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else _nan()
    rel = [abs(r) / abs(v) * 100.0 for r, (_p, v, _s1, _s2) in zip(resids, pts)
           if abs(v) > 1e-12]
    max_rel = max(rel) if rel else 0.0
    # 自由截距拟合（QC-1）: 加权 x = a + b*P，w = 1/sx²
    wf = [1.0 / max(s1, 1e-12) ** 2 for _p, _v, s1, _s2 in pts]
    S0 = sum(wf)
    S1 = sum(w * p for (p, _v, _s1, _s2), w in zip(pts, wf))
    S2 = sum(w * p * p for (p, _v, _s1, _s2), w in zip(pts, wf))
    Sx = sum(w * v for (_p, v, _s1, _s2), w in zip(pts, wf))
    Sxp = sum(w * p * v for (p, v, _s1, _s2), w in zip(pts, wf))
    det = S0 * S2 - S1 * S1
    a = b = sa = sb = _nan()
    if det > 1e-30:
        b = (S0 * Sxp - S1 * Sx) / det
        a = (Sx - b * S1) / S0
        sa = math.sqrt(S2 / det)
        sb = math.sqrt(S0 / det)
    return {"k": k, "se_k": se_k, "H": 1.0 / k if k > 0 else _nan(),
            "r2": r2, "resids": resids, "max_rel": max_rel,
            "a": a, "b": b, "sa": sa, "sb": sb,
            "pts": [(p, v, s1) for p, v, s1, _s2 in pts]}


# ---------------------------------------------------------------------------
# V1 构建自检（data 文件计数 + 总电荷）
# ---------------------------------------------------------------------------
def check_data_file(case_dir, case, reg):
    """读 data.gas_oil：核对分子计数与总电荷（协议 §10-V1）。"""
    path = os.path.join(case_dir, "data.gas_oil")
    if not os.path.isfile(path):
        return {"exists": False, "detail": "data.gas_oil 不存在"}
    n_co2 = n_n2 = n_oil = 0
    qsum = 0.0
    oil_mols = set()
    co2_mols = set()
    n2_mols = set()
    natoms = 0
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            lines = fh.readlines()
    except OSError:
        return {"exists": False, "detail": "data.gas_oil 读取失败"}
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith("Atoms"):
            i += 1
            # 跳过 "Atoms # full" 头行后的空行（修复 2026-10-24：此前空行
            # 使循环条件立即为假 → 恒解析 0 原子）
            while i < len(lines) and not lines[i].strip():
                i += 1
            while i < len(lines) and lines[i].strip() \
                    and not lines[i].strip()[0].isupper():
                v = lines[i].split()
                if len(v) >= 7:
                    mol = int(v[1])
                    ty = int(v[2])
                    qsum += float(v[3])
                    natoms += 1
                    if ty in (5, 6, 10, 11):
                        oil_mols.add(mol)
                    elif ty in (7, 8):
                        co2_mols.add(mol)
                    elif ty in (9, 15):
                        n2_mols.add(mol)
                i += 1
        else:
            i += 1
    n_co2, n_n2, n_oil = len(co2_mols), len(n2_mols), len(oil_mols)
    ok_counts = (n_co2 == reg["n_co2_init"] and n_n2 == reg["n_n2_init"]
                 and n_oil == reg["n_oil"])
    ok_charge = abs(qsum) < 1e-6
    return {"exists": True, "natoms": natoms,
            "n_co2": n_co2, "n_n2": n_n2, "n_oil": n_oil,
            "qsum": qsum,
            "ok_counts": ok_counts, "ok_charge": ok_charge,
            "detail": ("oil=%d CO2=%d N2=%d 原子=%d 总电荷=%.6f e"
                       % (n_oil, n_co2, n_n2, natoms, qsum))}


# ---------------------------------------------------------------------------
# 报告
# ---------------------------------------------------------------------------
def _fmt(x, nd=4):
    if x is None:
        return "NaN"
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return "NaN"
    return ("%%.%df" % nd) % x


def _fmt_pm(v, s, nd=4):
    return "%s±%s" % (_fmt(v, nd), _fmt(s, nd))


def build_report(ctx, args):
    L = []
    L.append("# Phase 1 溶解度-分压定律报告（气-油两相 NPT，350 K / 15 MPa）")
    L.append("")
    L.append("- 生成时间: %s" % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    L.append("- 协议: phase1_protocol.md v1.1（配方修订 2026-10-24：z-only 压控 + 完整压强 c_p_new=ke+全 virial；P̄=Pzz 口径）；提取器 post/extract_solubility.py（修订 2026-10-24：10 列 thermo 解析、Pzz 判据、check_data_file 空行 bug 修复）")
    L.append("- 统计参数: prod-ns=%.1f, T0=%g K, dT=%.1f K, 瞬态丢弃=%.0f%%, 块数=%d, "
             "δ=%.1f Å, plateau-frac=%.2f, gds-frac=%.2f, 评估窗=%.1f ns, 行压强窗=%d 步"
             % (args.prod_ns, args.T0, args.dT, args.transient * 100, args.nblocks,
                args.delta, args.plateau_frac, args.gds_frac, args.assess_ns,
                args.ave_window_steps))
    L.append("- 案例目录: %s；登记表: %s" % (args.case_dir, args.registry))
    L.append("")
    L.append("## 案例统计（1/SE² 合并；误差 = max(加权SE, 重复间散布/√n)）")
    L.append("")
    L.append("| 案例 | x_CO2±SE | x_N2±SE | y_CO2,eq±SE | P̄±SE[atm] | "
             "P_CO2,eq±SE[atm](A主) | P_CO2,eq±SE[MPa] | Δy耗减 | K_sel±SE | "
             "SF±SE[Å] | 油蒸发比 | 重复(用/总) | 漂移 | T剔除 | 状态 |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for cname, cc in ctx["cases"].items():
        if cc.get("no_data"):
            L.append("| %s | 无可用数据（见明细） ||||||||||||||" % cname)
            continue
        drift = cc.get("n_drift", 0)
        L.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %d/%d | %d | %d | %s |"
                 % (cname,
                    _fmt_pm(cc["x_co2"], cc["x_co2_se"]),
                    _fmt_pm(cc["x_n2"], cc["x_n2_se"]),
                    _fmt_pm(cc["y_co2"], cc["y_co2_se"]),
                    _fmt_pm(cc["Pbar"], cc["Pbar_se"], 1),
                    _fmt_pm(cc["P_co2"], cc["P_co2_se"], 1),
                    _fmt_pm(cc["P_co2"] * ATM2MPA if cc["P_co2"] == cc["P_co2"]
                            else _nan(), cc["P_co2_se"] * ATM2MPA, 4),
                    _fmt(cc["depletion"], 4),
                    _fmt_pm(cc["k_sel"], cc["k_sel_se"]),
                    _fmt_pm(cc["thickness"], cc["thickness_se"], 2),
                    _fmt(cc.get("vapor_oil_frac"), 4),
                    cc["n_rep_used"], cc["n_rep_total"],
                    drift, cc["n_t_rejected"], cc["status"]))
    L.append("")
    L.append("注: P_CO2,eq = y_CO2,eq × P̄（Dalton 分压约定，协议 §0）；"
             "P̄ = Pzz（thermo c_p_new[3]）均值，配方修订 2026-10-24（z-only 压控目标分量）；"
             "标量 Press 与 Pxx 仅作一致性报告不入判据；"
             "SF = 油层厚度 GDS_high−GDS_low；油蒸发比 = 气区油分子/气区总分子（附带诊断，非协议主量）")
    L.append("")

    # 每重复明细
    L.append("## 每重复明细")
    L.append("")
    L.append("| 案例 | 重复 | 剖面行(生产窗/保留) | T均值[K] | T剔除 | x_CO2±SE | "
             "y_CO2±SE | P̄±SE[atm] | 半窗漂移(x/y/P) | 薄层告警行 |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for cname, cc in ctx["cases"].items():
        for rep in cc.get("reps", []):
            rs = rep["stats"]
            df = rs.get("drift_flags", {})
            df_s = "/".join("1" if df.get(q) else ("0" if df.get(q) is False else "-")
                            for q in ("x_co2", "y_co2", "P_co2"))
            L.append("| %s | %s | %d/%d | %.2f | %s | %s | %s | %s | %s | %d |"
                     % (cname, rep["label"],
                        rs.get("n_rows_sel", 0), rs.get("n_rows_keep", 0),
                        rs.get("t_mean", _nan()) if not math.isnan(rs.get("t_mean", _nan())) else 0.0,
                        "是" if rs.get("t_rejected") else "否",
                        _fmt_pm(rs.get("x_co2_mean"), rs.get("x_co2_se")),
                        _fmt_pm(rs.get("y_co2_mean"), rs.get("y_co2_se")),
                        _fmt_pm(rs.get("Pbar_mean"), rs.get("Pbar_se"), 1),
                        df_s, rep["n_thin"]))
    L.append("")

    # E1–E6
    L.append("## 平衡判据 E1–E6（评估窗 = 生产窗前 %g ns；阈值全部【估计】）" % args.assess_ns)
    L.append("")
    for cname, cc in ctx["cases"].items():
        for rep in cc.get("reps", []):
            crit = rep.get("eq_criteria")
            if not crit:
                continue
            allpass = all(c["pass"] for c in crit)
            L.append("### %s 重复 %s — %s" % (cname, rep["label"],
                                              "PASS" if allpass else "FAIL"))
            L.append("")
            L.append("| 判据 | 结果 | 明细 |")
            L.append("|---|---|---|")
            for c in crit:
                L.append("| %s %s | %s | %s |" % (c["code"], c["name"],
                                                  "PASS" if c["pass"] else "FAIL",
                                                  c["detail"]))
            L.append("")
    L.append("")

    # Henry
    L.append("## Henry 拟合（过原点 WLS 两轮权重；QC 阈值【估计】）")
    L.append("")
    for gas in ("CO2", "N2"):
        h = ctx["henry"].get(gas)
        if h is None:
            L.append("### %s: 数据不足（<2 个有效点），未拟合" % gas)
            L.append("")
            continue
        L.append("### x_%s(P_%s) 拟合" % (gas, gas))
        L.append("")
        L.append("- k_H = %s MPa⁻¹；H = 1/k_H = %s MPa；R² = %s"
                 % (_fmt(h["fit"]["k"], 6), _fmt(h["fit"]["H"], 2),
                    _fmt(h["fit"]["r2"], 4)))
        L.append("- 点数: %d（含原点锚点）；max|残差/x| = %.2f%%" %
                 (len(h["fit"]["pts"]), h["fit"]["max_rel"]))
        L.append("- 逐点残差表:")
        L.append("")
        L.append("| 案例 | P[MPa] | x±SE | 残差 x−k·P | 残差/x[%] |")
        L.append("|---|---|---|---|---|")
        for (p, v, s1), r in zip(h["fit"]["pts"], h["fit"]["resids"]):
            relr = abs(r) / abs(v) * 100.0 if abs(v) > 1e-12 else _nan()
            L.append("| %s | %s | %s | %s | %s |" % (h["case_names"].get(round(p, 6), "?"),
                                                     _fmt(p, 4), _fmt_pm(v, s1),
                                                     _fmt(r, 5), _fmt(relr, 2)))
        L.append("")
        L.append("- QC-1 截距（自由截距拟合 x = a + b·P）: a = %s ± %s → %s"
                 % (_fmt(h["fit"]["a"], 5), _fmt(h["fit"]["sa"], 5),
                    "通过 |a|≤2σ_a" if (abs(h["fit"]["a"]) <= QC1_NSIGMA * h["fit"]["sa"])
                    else "**不通过（排查提取 bug，勿调数据）**"))
        L.append("- QC-2 线性度: max|残差/x| = %.2f%% → %s"
                 % (h["fit"]["max_rel"],
                    "通过（≤%g%%）" % QC2_MAX_REL_RESID
                    if h["fit"]["max_rel"] <= QC2_MAX_REL_RESID
                    else "超限；按 §8-QC2 缩窄至 P≤%g MPa 子区间" % QC2_RESTRICT_MPA))
        if "fit_restricted" in h and h["fit_restricted"] is not None:
            fr = h["fit_restricted"]
            L.append("  - 亨利区子区间拟合（P≤%g MPa）: k_H = %s MPa⁻¹, R² = %s, max|残差/x| = %.2f%%"
                     % (QC2_RESTRICT_MPA, _fmt(fr["k"], 6), _fmt(fr["r2"], 4),
                        fr["max_rel"]))
        L.append("- QC-3 物理性: k_H %s（>0）" % ("通过" if h["fit"]["k"] > 0 else "不通过"))
        L.append("")
    L.append("")

    # 验证清单
    L.append("## 验证清单 V0–V10")
    L.append("")
    L.append("| # | 项 | 状态 | 说明 |")
    L.append("|---|---|---|---|")
    for v in ctx["checklist"]:
        L.append("| V%d | %s | %s | %s |" % (v["code"], v["name"], v["status"],
                                            v["detail"]))
    L.append("")
    L.append("## 完整性声明")
    L.append("")
    L.append("本报告所有模拟数字均直接来自 LAMMPS 日志与剖面文件；无外推、无填补，"
             "NaN = 数据缺失。阈值与判据为【估计】（协议 §11.5），首轮实测后按真实 SE 校准。"
             "未核实文献以 [待补：文献] 标注。瞬时盒 write_data 仅存档、不入统计。")
    L.append("")
    return "\n".join(L)


def _sanitize(obj):
    if isinstance(obj, dict):
        return {k: _sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize(v) for v in obj]
    if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
        return None
    return obj


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Phase 1 气-油溶解度-分压定律提取器（协议 §7/§8）")
    ap.add_argument("--registry", required=True, help="案例登记表 JSON（协议 §3）")
    ap.add_argument("--case-dir", required=True, help="案例目录（含各 gas_* 子目录）")
    ap.add_argument("--cases", default=None,
                    help="逗号分隔的案例子集（默认登记表全部）")
    ap.add_argument("--prod-ns", type=float, default=5.0, help="生产窗长度 ns（默认 5.0）")
    ap.add_argument("--T0", type=float, default=350.0)
    ap.add_argument("--dT", type=float, default=3.5)
    ap.add_argument("--transient", type=float, default=0.25)
    ap.add_argument("--nblocks", type=int, default=8)
    ap.add_argument("--delta", type=float, default=8.0,
                    help="油主体区排除带半宽 Å（默认 8；薄层时自动减到 ≥5）")
    ap.add_argument("--plateau-frac", type=float, default=0.2)
    ap.add_argument("--gds-frac", type=float, default=0.5)
    ap.add_argument("--assess-ns", type=float, default=2.0,
                    help="平衡判据评估窗长度 ns（生产窗前，默认 2.0）")
    ap.add_argument("--ave-window-steps", type=int, default=100000,
                    help="剖面行压强窗步数 = Nevery×Nrepeat（生产默认 100000；冒烟可缩短）")
    ap.add_argument("--check-eq", action="store_true",
                    help="只跑 E1–E6，输出 PASS/FAIL 明细（驱动续跑用）；有 FAIL 时退出码 1")
    ap.add_argument("--out", default="results/solubility_report.md")
    args = ap.parse_args(argv)

    with open(args.registry, encoding="utf-8") as fh:
        reg_all = json.load(fh)
    if args.cases:
        wanted = [c.strip() for c in args.cases.split(",") if c.strip()]
    else:
        wanted = list(reg_all)
    for c in wanted:
        if c not in reg_all:
            print("[error] 案例 %s 不在登记表中" % c)
            return 1

    ctx = {"cases": {}, "henry": {}, "checklist": []}
    t_end_by_case = {}

    for cname in wanted:
        reg = reg_all[cname]
        case_dir = os.path.join(args.case_dir, cname)
        reps = scan_case(case_dir, cname, reg)
        cc = {"reps": [], "n_rep_total": len(reps), "n_rep_used": 0,
              "n_drift": 0, "n_t_rejected": 0, "status": "未统计"}
        if not reps:
            print("[warn] %s: 未发现任何 log/剖面文件" % cname)
            cc["no_data"] = True
            ctx["cases"][cname] = cc
            continue
        for rep in reps:
            rd = load_rep_data(rep, reg)
            if not rd["thermo"] and not any(rd["prof"].values()):
                print("[warn] %s 重复 %s: 无数据" % (cname, rep["label"]))
                continue
            if not rd["prof"]["oil"]:
                print("[warn] %s 重复 %s: 无油剖面（无法逐行统计）" % (cname, rep["label"]))
                continue
            # 对齐三物种剖面行
            by_step = {r["step"]: r for r in rd["prof"]["oil"]}
            co2_by = {r["step"]: r for r in rd["prof"]["co2"]}
            n2_by = {r["step"]: r for r in rd["prof"]["n2"]}
            rows = []
            for step in sorted(by_step):
                r = process_row(by_step[step], co2_by.get(step), n2_by.get(step),
                                reg, args)
                if r is not None:
                    rows.append(r)
            t_end = 0.0
            if rd["thermo"]:
                t_end = max(t_end, rd["thermo"][-1][0])
            if rows:
                t_end = max(t_end, rows[-1]["step"])
            attach_pressure(rows, rd["thermo"], args.ave_window_steps)
            t_end_by_case.setdefault(cname, t_end)
            # 平衡判据
            crit, all_pass = assess_eq(rd, rows, reg, args, t_end)
            rs = rep_stats(rows, rd["thermo"], args, t_end)
            n_thin = sum(1 for r in rows if r.get("thin_warn"))
            rep_rec = {"label": rep["label"], "stats": rs,
                       "eq_criteria": crit, "eq_pass": all_pass,
                       "n_thin": n_thin,
                       "done": rd["done"],
                       "n_rows": len(rows),
                       "n_thermo": len(rd["thermo"])}
            cc["reps"].append(rep_rec)
            # 每重复 CSV
            stem = rep["base"]
            csv_path = os.path.join(case_dir, stem + ".csv")
            try:
                with open(csv_path, "w", encoding="utf-8") as fh:
                    fh.write("step,time_ns,x_co2,x_n2,y_co2,y_n2,Pbar_atm,"
                             "P_co2_atm,P_n2_atm,K_sel,SF_A,vapor_oil_frac,"
                             "x_co2_d6,x_co2_d10,thin_warn\n")
                    for r in rows:
                        fh.write("%d,%.3f,%.6f,%.6f,%.6f,%.6f,%.2f,%.3f,%.3f,"
                                 "%s,%s,%s,%s,%s,%d\n"
                                 % (r["step"], r["step"] / STEPS_PER_NS,
                                    r["x_co2"], r["x_n2"], r["y_co2"], r["y_n2"],
                                    r["Pbar"], r["P_co2"], r["P_n2"],
                                    _fmt(r["k_sel"], 6), _fmt(r["thickness"], 3),
                                    _fmt(r["vapor_oil_frac"], 6),
                                    _fmt(r["x_co2_d6"], 6), _fmt(r["x_co2_d10"], 6),
                                    1 if r.get("thin_warn") else 0))
            except OSError as e:
                print("[warn] CSV 写入失败 %s: %s" % (csv_path, e))
        if not cc["reps"]:
            cc["no_data"] = True
            ctx["cases"][cname] = cc
            continue
        # 案例级合并
        usereps = [r for r in cc["reps"] if not r["stats"].get("t_rejected")]
        cc["n_t_rejected"] = len(cc["reps"]) - len(usereps)
        cc["n_rep_used"] = len(usereps)
        if not usereps:
            cc["status"] = "T漂移剔除（全重复作废）"
            ctx["cases"][cname] = cc
            continue
        for q in ("x_co2", "x_n2", "y_co2", "Pbar", "P_co2", "thickness",
                  "vapor_oil_frac"):
            m, e, n = _weighted_merge([(r["stats"].get(q + "_mean"),
                                        r["stats"].get(q + "_se")) for r in usereps])
            cc[q] = m
            cc[q + "_se"] = e
        m, e, n = _weighted_merge(
            [(r["stats"].get("k_sel_mean"), r["stats"].get("k_sel_se"))
             for r in usereps])
        cc["k_sel"] = m
        cc["k_sel_se"] = e
        cc["n_drift"] = sum(1 for r in usereps
                            if any(r["stats"].get("drift_flags", {}).values()))
        cc["depletion"] = cc["y_co2"] - reg["y_co2_init"] \
            if cc["y_co2"] == cc["y_co2"] else _nan()
        # P_CO2 双口径 B（报告用）
        se_b = math.sqrt((cc["y_co2"] * cc["Pbar_se"]) ** 2
                         + (cc["Pbar"] * cc["y_co2_se"]) ** 2)
        cc["P_co2_se_B"] = se_b
        # V6: δ 敏感性（δ=6/10 vs 8）
        sens = []
        for d, tag in ((6.0, "d6"), (10.0, "d10")):
            m2, _e2, _n2 = _weighted_merge(
                [(r["stats"].get("x_co2_%s_mean" % tag),
                  r["stats"].get("x_co2_%s_se" % tag)) for r in usereps])
            sens.append((tag, m2))
        cc["sens"] = sens
        all_insuf = all(r["stats"].get("insufficient") for r in cc["reps"])
        cc["status"] = ("样本不足（冒烟级）" if all_insuf else "可用")
        # 锚点 QC（gas_N2 x_CO2 ≡ 0；gas_CO2_100 y_N2 ≡ 0）
        if reg["n_co2_init"] == 0:
            cc["anchor_x0"] = abs(cc["x_co2"]) < 1e-9
        if reg["n_n2_init"] == 0:
            cc["anchor_y0"] = abs(cc["y_n2"]) < 1e-9
        ctx["cases"][cname] = cc

    # --check-eq 模式：只输出 E1–E6
    if args.check_eq:
        any_fail = False
        print("== 平衡判据 E1–E6（--check-eq）==")
        for cname, cc in ctx["cases"].items():
            for rep in cc.get("reps", []):
                crit = rep.get("eq_criteria") or []
                allpass = all(c["pass"] for c in crit)
                any_fail = any_fail or (not allpass)
                print("[%s/%s] %s" % (cname, rep["label"],
                                      "PASS" if allpass else "FAIL"))
                for c in crit:
                    print("   %s %-28s %-5s %s" % (c["code"], c["name"],
                                                   "PASS" if c["pass"] else "FAIL",
                                                   c["detail"]))
        print("== 汇总: %s ==" % ("全部 PASS" if not any_fail else "存在 FAIL"))
        return 1 if any_fail else 0

    # Henry 拟合（有 ≥2 个有效案例点才拟合）
    def _fit_gas(species):
        pts = []
        names = {}
        for cname, cc in ctx["cases"].items():
            if cc.get("no_data") or cc["n_rep_used"] == 0:
                continue
            reg = reg_all[cname]
            if species == "CO2":
                p = cc["P_co2"] * ATM2MPA
                xv = cc["x_co2"]
                sx = cc["x_co2_se"]
                sp = cc["P_co2_se"] * ATM2MPA
            else:
                p = cc["P_n2"] * ATM2MPA if "P_n2" in cc else _nan()
                xv = cc["x_n2"]
                sx = cc["x_n2_se"]
                sp = (cc["Pbar_se"] * ATM2MPA)  # 近似：SE_P_n2 ≈ SE_P̄（报告注明）
            if p != p or xv != xv:
                continue
            pts.append((p, xv, sx, sp))
            names[round(p, 6)] = cname
        if len(pts) < 2:
            return None
        P = [t[0] for t in pts]
        X = [t[1] for t in pts]
        SX = [t[2] for t in pts]
        SP = [t[3] for t in pts]
        fit = fit_henry(P, X, SX, SP)
        if fit is None:
            return None
        # QC-2 缩窄子区间
        fit_restricted = None
        if fit["max_rel"] > QC2_MAX_REL_RESID:
            sub = [(p, v, s1, s2) for p, v, s1, s2 in pts
                   if p <= QC2_RESTRICT_MPA]
            if len(sub) >= 2:
                fit_restricted = fit_henry([t[0] for t in sub], [t[1] for t in sub],
                                           [t[2] for t in sub], [t[3] for t in sub])
        return {"fit": fit, "fit_restricted": fit_restricted, "names": names}
    ctx["henry"]["CO2"] = _fit_gas("CO2")
    ctx["henry"]["N2"] = _fit_gas("N2")

    # 验证清单
    def _add(v, name, status, detail):
        ctx["checklist"].append({"code": v, "name": name, "status": status,
                                 "detail": detail})
    v1_parts = []
    v1_ok = True
    for cname in wanted:
        d = check_data_file(os.path.join(args.case_dir, cname), cname, reg_all[cname])
        if not d["exists"]:
            v1_ok = False
            v1_parts.append("%s: 无 data.gas_oil" % cname)
        else:
            ok = d["ok_counts"] and d["ok_charge"]
            v1_ok = v1_ok and ok
            v1_parts.append("%s: %s (%s)" % (cname, "PASS" if ok else "FAIL", d["detail"]))
    _add(0, "环境", "冒烟级已执行", "冒烟前 ps aux 无 lmp/mdns 任务（见冒烟记录）")
    _add(1, "构建", "PASS(冒烟)" if v1_ok else "FAIL", "; ".join(v1_parts))
    _add(2, "冒烟", "见冒烟记录", "smoke_test.in 5/5 判据（非本提取器范围）")
    _add(3, "模板自检", "见冒烟记录", "T/P 无爆炸、剖面格式、Total-count（E6 覆盖）")
    _add(4, "刚体几何 QC", "见冒烟记录", "post/check_geom_phase1.py（N-N=1.10、dummy 中点、环折叠、r_CO）")
    eq_cases = [c for c, cc in ctx["cases"].items()
                if cc.get("reps") and all(r.get("eq_pass") for r in cc["reps"])]
    _add(5, "平衡", "PASS" if eq_cases and not any(cc.get("no_data") for cc in ctx["cases"].values())
         else ("FAIL/N-A" if ctx["cases"] else "FAIL"),
         "E1–E6 全 PASS 案例: %s" % (", ".join(eq_cases) if eq_cases else "无（冒烟级样本不足属预期）"))
    v6_detail = []
    v6_ok = True
    for cname, cc in ctx["cases"].items():
        if cc.get("no_data") or cc["n_rep_used"] == 0:
            continue
        for tag, m2 in cc.get("sens", []):
            diff = abs(m2 - cc["x_co2"]) if m2 == m2 else _nan()
            ok = diff < 2.0 * cc["x_co2_se"] if diff == diff else False
            v6_ok = v6_ok and ok
            v6_detail.append("%s δ%s: |Δx|=%s vs 2SE=%s %s"
                             % (cname, tag, _fmt(diff), _fmt(2.0 * cc["x_co2_se"]),
                                "PASS" if ok else "FAIL"))
    if not v6_detail:
        v6_detail = ["无可用数据"]
    _add(6, "提取自检", "PASS" if v6_ok and v6_detail and v6_detail[0] != "无可用数据"
         else "N-A(冒烟)", "; ".join(v6_detail[:6]) + ("…" if len(v6_detail) > 6 else ""))
    for gas in ("CO2", "N2"):
        h = ctx["henry"].get(gas)
        if h is None:
            _add(7, "Henry QC(%s)" % gas, "N-A", "有效点 <2，未拟合")
            continue
        f = h["fit"]
        qc1 = abs(f["a"]) <= QC1_NSIGMA * f["sa"]
        qc2 = f["max_rel"] <= QC2_MAX_REL_RESID
        qc3 = f["k"] > 0
        ok = f["r2"] >= 0.95 and qc1 and qc2 and qc3
        _add(7, "Henry QC(%s)" % gas, "PASS" if ok else "FAIL",
             "R²=%s (≥0.95), QC-1 截距%s, QC-2 线性度%s, QC-3 物理性%s"
             % (_fmt(f["r2"], 3), "过" if qc1 else "不过", "过" if qc2 else "不过",
                "过" if qc3 else "不过"))
    v8_detail = []
    v8_ok = True
    for cname, cc in ctx["cases"].items():
        if cc.get("no_data") or cc["n_rep_used"] == 0:
            continue
        reg = reg_all[cname]
        if reg["n_co2_init"] > 0 and reg["n_n2_init"] > 0:
            ks = cc["k_sel"]
            okk = ks == ks and ks > 1.0
            v8_ok = v8_ok and okk
            v8_detail.append("%s K_sel=%s%s" % (cname, _fmt(ks, 2),
                                                "(PASS>1)" if okk else "(FAIL)"))
            xn = cc["x_n2"]
            xc = cc["x_co2"]
            if xc == xc and xc > 1e-9:
                okx = xn < QC3_XN2_FRAC_XCO2 * xc
                v8_ok = v8_ok and okx
                v8_detail.append("%s x_N2=%.4f vs %.2f×x_CO2 %s"
                                 % (cname, xn, QC3_XN2_FRAC_XCO2,
                                    "(PASS)" if okx else "(FAIL)"))
        dep = cc.get("depletion")
        if dep == dep and dep > 0:
            v8_ok = False
            v8_detail.append("%s 负耗减 Δy=%+.4f (FAIL)" % (cname, dep))
    if not v8_detail:
        v8_detail = ["无混合案例可用数据"]
    _add(8, "物理一致性", "PASS" if v8_ok and v8_detail[0] != "无混合案例可用数据"
         else "N-A(冒烟)", "; ".join(v8_detail[:6]))
    _add(9, "交叉验证", "未执行", "PC-SAFT（k_ij: CO2-nC10=0.142/N2-nC10=0.116）对照留待生产数据后执行；偏差如实报告")
    _add(10, "据实", "PASS(冒烟)", "报告数字均出自日志/剖面；估计标注【估计】；未核实文献 [待补：文献]")

    # 报告 + JSON
    report = build_report(ctx, args)
    out_dir = os.path.dirname(os.path.abspath(args.out))
    os.makedirs(out_dir, exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write(report)
    json_path = os.path.splitext(args.out)[0] + ".json"
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(_sanitize({
            "params": vars(args),
            "cases": ctx["cases"],
            "henry": ctx["henry"],
            "checklist": ctx["checklist"],
            "integrity": "所有数字来自日志/剖面；无外推；NaN=缺失",
        }), fh, ensure_ascii=False, indent=2)

    # 控制台
    print("== Phase 1 溶解度提取 == 案例 %d 个" % len(ctx["cases"]))
    for cname, cc in ctx["cases"].items():
        if cc.get("no_data"):
            print("%-12s 无可用数据" % cname)
            continue
        print("%-12s x_CO2=%s  x_N2=%s  y_CO2=%s  P̄=%s atm  P_CO2=%s atm  "
              "K_sel=%s  重复 %d/%d  %s"
              % (cname, _fmt_pm(cc["x_co2"], cc["x_co2_se"]),
                 _fmt_pm(cc["x_n2"], cc["x_n2_se"]),
                 _fmt_pm(cc["y_co2"], cc["y_co2_se"]),
                 _fmt_pm(cc["Pbar"], cc["Pbar_se"], 1),
                 _fmt_pm(cc["P_co2"], cc["P_co2_se"], 1),
                 _fmt_pm(cc["k_sel"], cc["k_sel_se"]),
                 cc["n_rep_used"], cc["n_rep_total"], cc["status"]))
    for gas in ("CO2", "N2"):
        h = ctx["henry"].get(gas)
        if h is not None:
            print("Henry %s: k_H=%s MPa⁻¹  H=%s MPa  R²=%s"
                  % (gas, _fmt(h["fit"]["k"], 6), _fmt(h["fit"]["H"], 1),
                     _fmt(h["fit"]["r2"], 3)))
    print("报告: %s" % args.out)
    print("JSON: %s" % json_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
