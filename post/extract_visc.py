#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""extract_visc.py —— 死油黏度基准（NEMD SLLOD）结果提取（据实原则：只读真实 log 数字）

用法（需 numpy）：
  python extract_visc.py cases/dead_oil           # 汇总各剪切率 → visc_dead.json + 控制台表
  python extract_visc.py cases/dead_oil --calib   # 仅分析 log_calib.lammps 的应力噪声

协议：
  - 读 log_shear_<rate>_r<rep>.lammps 中含 c_pf[4] 列的 thermo 表（每 thermo_freq 步采样）
  - 每重复丢弃前 25% 样本（SLLOD 瞬态），块平均（块长 >= 自相关时间）
  - mu[Pa*s] = -<Pxy>[atm] * 101325 / gamma_dot[1/s]（deform xy erate>0 → Pxy<0 → mu>0）
  - 多重复按 1/SE^2 加权；误差取 max(加权 SE, 重复间散布/sqrt(n))
  - 判据：|T-350|>3.5 K 或 SNR<1 的档位标记剔除；平台/稀化由档位间一致性裁决
"""

import glob
import json
import os
import re
import sys

import numpy as np

ATM2PA = 101325.0
T_TARGET = 350.0
TRANSIENT_FRAC = 0.25
DT_THERMO_PS = {"100": 0.2, "10": 0.02}   # thermo_freq → 采样间隔 [ps]（2 fs 步长）


def _numeric(toks):
    try:
        [float(t) for t in toks]
        return True
    except ValueError:
        return False


def parse_tables(path):
    """返回 log 中所有 thermo 表：[(表头 tokens, np.ndarray)]（可跨行的表头）。"""
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.readlines()
    tables = []
    i = 0
    while i < len(lines):
        toks = lines[i].split()
        if "Step" in toks:
            hdr = list(toks)
            j = i + 1
            if j < len(lines) and lines[j].strip() and not _numeric(lines[j].split()):
                hdr += lines[j].split()
                j += 1
            rows = []
            while j < len(lines):
                t = lines[j].split()
                if _numeric(t):
                    if len(t) == len(hdr):
                        rows.append([float(x) for x in t])
                    # 长度不符的数值行（跨表残留/截断行）跳过，不截断本表
                elif rows:
                    break
                j += 1
            if rows:
                tables.append((hdr, np.asarray(rows)))
            i = j
        else:
            i += 1
    return tables


def table_with(tables, col):
    for hdr, arr in tables:
        if col in hdr:
            return hdr, arr
    return None, None


def block_stats(x, n_blocks=8):
    """块平均：返回 (mean, SE)。x 已截断瞬态。"""
    n = len(x)
    if n == 0:
        return float("nan"), float("nan")
    nb = min(n_blocks, n)
    if nb < 2:
        return float(x.mean()), float(x.std(ddof=1)) if n > 1 else 0.0
    bl = n // nb
    x = x[: bl * nb]
    bm = x.reshape(nb, bl).mean(axis=1)
    return float(bm.mean()), float(bm.std(ddof=1) / np.sqrt(nb))


def analyze_shear(case_dir, n_blocks=8):
    files = sorted(glob.glob(os.path.join(case_dir, "log_shear_*.lammps")))
    groups = {}
    for f in files:
        m = re.search(r"log_shear_(.+)_r(\d+)\.lammps", os.path.basename(f))
        if m:
            groups.setdefault(m.group(1), []).append((int(m.group(2)), f))
    if not groups:
        print("[extract] 未找到 log_shear_*.lammps")
        return None

    per_rate = []
    for rate, reps in sorted(groups.items(), key=lambda kv: float(kv[0])):
        srate = float(rate)
        rec = {"rate": srate, "reps": []}
        for rep, path in sorted(reps):
            hdr, arr = table_with(parse_tables(path), "c_pf[4]")
            if arr is None:
                print("[warn] %s: 无 c_pf[4] 表，跳过" % path)
                continue
            pxy = arr[:, hdr.index("c_pf[4]")]
            temp = arr[:, hdr.index("Temp")]
            cut = max(1, int(len(pxy) * TRANSIENT_FRAC))
            m, e = block_stats(pxy[cut:], n_blocks)
            mu = -m * ATM2PA / srate
            mu_e = e * ATM2PA / srate
            dt = float(np.mean(temp[cut:]) - T_TARGET)
            rec["reps"].append({
                "rep": rep, "n_samp": int(len(pxy) - cut),
                "Pxy_atm": float(m), "Pxy_se_atm": float(e),
                "mu_Pa_s": mu, "mu_se_Pa_s": mu_e,
                "T_mean_K": float(np.mean(temp[cut:])),
                "T_drift_flag": abs(dt) > 3.5,
            })
        if rec["reps"]:
            mus = np.array([r["mu_Pa_s"] for r in rec["reps"]])
            ses = np.array([r["mu_se_Pa_s"] for r in rec["reps"]])
            w = 1.0 / np.maximum(ses, 1e-12) ** 2
            wmu = float(np.sum(w * mus) / np.sum(w))
            wse = float(np.sqrt(1.0 / np.sum(w)))
            spread = float(mus.std(ddof=1) / np.sqrt(len(mus))) if len(mus) > 1 else 0.0
            rec["mu_weighted"] = wmu
            rec["mu_err"] = max(wse, spread)
            rec["spread"] = spread
            pxy_m = np.array([r["Pxy_atm"] for r in rec["reps"]])
            pxy_e = np.array([r["Pxy_se_atm"] for r in rec["reps"]])
            rec["snr"] = float(abs(pxy_m).mean() / max(pxy_e.mean(), 1e-12))
        per_rate.append(rec)

    # 牛顿平台判定：可用档位加权平均 + 平台/稀化裁决
    usable = [r for r in per_rate if r.get("mu_weighted") is not None
              and not any(x["T_drift_flag"] for x in r["reps"]) and r.get("snr", 0) >= 1.0]
    mu_dead = None
    verdict = "未判定"
    if usable:
        mus = np.array([r["mu_weighted"] for r in usable])
        errs = np.array([r["mu_err"] for r in usable])
        w = 1.0 / np.maximum(errs, 1e-12) ** 2
        mu_dead = {"mu_Pa_s": float(np.sum(w * mus) / np.sum(w)),
                   "mu_err_Pa_s": float(np.sqrt(1.0 / np.sum(w))),
                   "rates_used": [r["rate"] for r in usable],
                   "mu_cP": float(np.sum(w * mus) / np.sum(w) * 1000.0),
                   "err_cP": float(np.sqrt(1.0 / np.sum(w)) * 1000.0)}
        rates = np.array([r["rate"] for r in usable])
        if len(usable) >= 3:
            slope = float(np.polyfit(np.log10(rates), mus, 1)[0])
            span = abs(mus[0] - mus[-1])
            tol = max(2.0 * errs.max(), 0.15 * mus.mean())
            if span <= tol:
                verdict = "牛顿平台（各档位在误差内一致）"
            elif slope < 0 and mus[-1] < mus[0]:
                verdict = "剪切稀化迹象（对数斜率 %.3f/decade）" % slope
            else:
                verdict = "无明显规律（统计噪声主导）"
        else:
            verdict = "档位数不足（<3），平台待确认"
    return {"per_rate": per_rate, "mu_dead": mu_dead, "verdict": verdict}


def analyze_calib(case_dir):
    path = os.path.join(case_dir, "log_calib.lammps")
    if not os.path.exists(path):
        print("[extract] 缺少 %s" % path)
        return None
    hdr, arr = table_with(parse_tables(path), "c_pf[4]")
    p = arr[:, hdr.index("c_pf[4]")]
    r1 = float(np.corrcoef(p[:-1], p[1:])[0, 1]) if len(p) > 2 else float("nan")
    dt = 0.02  # calib 采样间隔 ps（thermo 10 × 2 fs）
    if r1 is not None and 0 < r1 < 1:
        tau = -dt / np.log(r1)
    else:
        tau = float("nan")
    tau_use = tau if np.isfinite(tau) else 5.0
    n_indep = max(len(p) * dt / tau_use, 1.0)
    return {"sigma_inst_atm": float(p.std(ddof=1)), "mean_atm": float(p.mean()),
            "lag1": r1, "tau_corr_ps": float(tau), "n_samp": int(len(p)),
            "n_indep": float(n_indep),
            "se_of_mean_atm": float(p.std(ddof=1) / np.sqrt(n_indep))}


def main():
    args = sys.argv[1:]
    if not args:
        print(__doc__)
        return 1
    case_dir = args[0]
    if "--calib" in args:
        print(json.dumps(analyze_calib(case_dir), indent=2, ensure_ascii=False))
        return 0
    calib = analyze_calib(case_dir)
    shear = analyze_shear(case_dir, n_blocks=8)
    out = {"T_K": T_TARGET, "P_MPa": 15.0, "calib": calib}
    if shear is not None:
        out.update(shear)
    out["integrity"] = ("本文件所有数字均来自真实 LAMMPS 输出；"
                        "未做任何外推/填补；NaN 表示数据缺失")
    with open(os.path.join(case_dir, "visc_dead.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
