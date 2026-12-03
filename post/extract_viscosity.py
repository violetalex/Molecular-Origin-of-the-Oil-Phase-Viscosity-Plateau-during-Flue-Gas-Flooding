#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""extract_viscosity.py —— 从 LAMMPS 日志提取 SLLOD NEMD 黏度（死油基准）

纯标准库（无 numpy），Windows / WSL 均可运行。据实原则：只读日志里的真实数字，
不做任何外推/填补；NaN 表示数据缺失。

用法:
  # 多日志（含多次重复）。新日志按 BLOCK_START/BLOCK_END 标记切块；
  # 无标记旧日志按"含 c_pf[4] 列的表 + 文件名速率"回退解析:
  python post/extract_viscosity.py cases/dead_oil_visc/log_shear_*.lammps \
      --out results/visc_benchmark_report.md
  # 无标记且文件名不含速率时，用 --gamma 显式给出
  # （只允许单个值，或与日志文件数一一对应）:
  python post/extract_viscosity.py log1.lammps log2.lammps --gamma 3e9

统计协议（设计协议第 5 节，逐条执行）:
  1) 瞬态: 每重复丢弃前 25% 样本（SLLOD 起振）
  2) 块平均: 剩余样本分 8 块, SE = sd(块均值)/sqrt(8)
  3) 多重复: 按 1/SE^2 加权合并; 档误差 = max(加权SE, 重复间散布/sqrt(n))
  4) 质控: |T-T0|>3.5 K 的重复剔除（整档全剔除则该档作废）; SNR<1 档只作佐证
  5) 平台/稀化: 相邻档加权均值差 > 2*sqrt(SE1^2+SE2^2) 判显著下降, 首个显著
     下降处为稀化起始; 单调性检验: 可用档全部相邻 Δmu 同号为正（单调递减,
     ≥2 个区间）→ 稀化趋势警告（验证代理 FIX: 2σ 检验对欠采样单次重复档
     不稳健, 全负 Δ 序列本身就是稀化证据）; 半窗漂移检验: 重复内 Pxy
     前半/后半均值差 > 2·SE → 非平稳警告（块平均 SE 低估）; 另报 log-log 斜率
  6) mu_dead = 稀化起始（或单调递减首降区间）以下的可用低率档加权平均
     （零剪切平台值）
公式: mu[Pa*s] = - <Pxy>[atm] * 101325 / gamma_dot[1/s]  (1 Pa*s = 1000 cP)
"""

import argparse
import glob
import json
import math
import os
import re
import sys
from datetime import datetime

ATM2PA = 101325.0

# ---- 文献基准（来源: 设计协议研究笔记; 混合规则估计, 非四组分混合物直接实测;
#      本脚本未独立复核这些文献值 —— 据实原则, 报告中如实标注）----
LIT_MU_COMP = {"nC5": 0.172, "nC10": 0.539, "nC16": 1.48, "toluene": 0.369}  # mPa*s @350K/15MPa
LIT_MU_DEAD_RANGE = (0.65, 0.73)  # Kendall-Monroe 0.728 / Grunberg-Nissan 0.670 +- G_ij 修正
LIT_MU_DEAD_MID = 0.69
LIT_TRA_PPE_BIAS = "约 -20% ~ -40%"  # TraPPE-UA 烷烃黏度系统性低估 (Payal 2012 / Messerly 2019 / JPCB 2019)

# 设计协议要求的重复数（设计代理协议第 3 节; 欠采样档位须警告, 验证代理 FIX）
DESIGN_REPS = {1e9: 2, 3e9: 4, 1e10: 3, 3e10: 3}

MARKER_START = re.compile(r"BLOCK_START\s+gdot=(\S+)\s+nsteps=(\d+)")
MARKER_END = re.compile(r"BLOCK_END\s+gdot=(\S+)")
FILE_RATE = re.compile(r"log_shear_([0-9.eE+\-]+)_r(\d+)")


# ---------------------------------------------------------------------------
# 日志解析
# ---------------------------------------------------------------------------
def _is_numeric(toks):
    try:
        for t in toks:
            float(t)
        return True
    except ValueError:
        return False


def parse_log(path):
    """解析一个日志 → blocks 列表, 每块 dict(gdot, nsteps, file, samples)。

    优先按 BLOCK_START/BLOCK_END 标记切块（shear.template 的日志解析契约）;
    无标记时回退为整文件单块（gdot=None, 由文件名/--gamma 补）, 且只收集表头
    含 c_pf[4] 的 thermo 表（跳过起跑 NVT 段的 step temp press 表）。
    samples 元素 = (step, T, Pxy)。
    """
    blocks = []
    cur = None
    header = []
    pending_cont = False
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    mode_marker = MARKER_START.search(text) is not None  # 文件含标记 → 标记模式
    for line in text.splitlines():
            s = line.strip()
            if not s:
                continue
            m = MARKER_START.match(s)
            if m:
                if cur is not None:
                    blocks.append(cur)
                cur = {"gdot": float(m.group(1)), "nsteps": int(m.group(2)),
                       "file": path, "samples": []}
                header = []
                pending_cont = False
                continue
            if MARKER_END.match(s):
                if cur is not None:
                    blocks.append(cur)
                    cur = None
                header = []
                pending_cont = False
                continue
            toks = s.split()
            if "Step" in toks:
                # 新 thermo 表头；回退模式下, 无 c_pf[4] 的表头切换即结束当前块
                if not mode_marker and cur is not None and "c_pf[4]" not in toks:
                    blocks.append(cur)
                    cur = None
                header = list(toks)
                pending_cont = True
                continue
            if pending_cont and not _is_numeric(toks):
                # 表头续行（LAMMPS 长表头跨两行）
                header += toks
                pending_cont = False
                continue
            pending_cont = False
            if not _is_numeric(toks) or len(toks) < 3:
                continue
            if cur is None:
                if mode_marker:
                    continue  # 标记模式：标记块之外的数据行（起跑 NVT 段）忽略
                if "c_pf[4]" not in header:
                    continue  # 回退模式：无 Pxy 列的表不收集
                cur = {"gdot": None, "nsteps": None, "file": path, "samples": []}
            if header:
                it = header.index("Temp") if "Temp" in header else 1
                ip = header.index("c_pf[4]") if "c_pf[4]" in header else 2
            else:
                it, ip = 1, 2  # 无表头兜底: 模板 thermo_style custom step temp c_pf[4] press
            if it >= len(toks) or ip >= len(toks):
                continue
            cur["samples"].append((float(toks[0]), float(toks[it]), float(toks[ip])))
    if cur is not None:
        blocks.append(cur)
    return blocks


def resolve_rate(path):
    """从文件名提取剪切率（log_shear_<rate>_r<rep>.lammps）; 失败返回 None。"""
    m = FILE_RATE.search(os.path.basename(path))
    if m:
        try:
            return float(m.group(1))
        except ValueError:
            return None
    return None


# ---------------------------------------------------------------------------
# 统计
# ---------------------------------------------------------------------------
def _mean(x):
    return sum(x) / len(x)


def _block_se(x, n_blocks):
    """块平均标准误: 数据均分 n_blocks 块, SE = sd(块均值)/sqrt(n_blocks)。"""
    n = len(x)
    if n == 0:
        return math.nan
    nb = min(n_blocks, n)
    if nb < 2:
        if n < 2:
            return 0.0
        m = _mean(x)
        var = sum((v - m) ** 2 for v in x) / (n - 1)
        return math.sqrt(var / n)
    bl = n // nb
    x = x[: bl * nb]
    bm = [_mean(x[b * bl:(b + 1) * bl]) for b in range(nb)]
    mb = _mean(bm)
    var = sum((b - mb) ** 2 for b in bm) / (nb - 1)
    return math.sqrt(var / nb)


def analyze_block(blk, transient, n_blocks, T0, dT):
    """单块（=单次重复）统计: 丢弃前 transient 比例样本后块平均。"""
    samples = blk["samples"]
    n = len(samples)
    if n == 0:
        return None
    cut = max(1, int(n * transient))
    keep = samples[cut:]
    pxy = [s[2] for s in keep]
    temps = [s[1] for s in keep]
    m_pxy = _mean(pxy)
    se_pxy = _block_se(pxy, n_blocks)
    mu = -m_pxy * ATM2PA / blk["gdot"]
    mu_se = se_pxy * ATM2PA / blk["gdot"]
    t_mean = _mean(temps)
    # 半窗漂移检验（验证代理 FIX: Pxy 窗内非平稳 → 块平均 SE 低估;
    # 前半/后半均值差 > 2·SE → 非平稳警告, 该重复数据仍用但须标注）
    half = len(pxy) // 2
    drift_atm = 0.0
    drift_flag = False
    if half >= 8:
        m1 = _mean(pxy[:half])
        m2 = _mean(pxy[half:])
        drift_atm = abs(m2 - m1)
        drift_flag = drift_atm > 2.0 * se_pxy
    return {
        "file": blk["file"], "gdot": blk["gdot"], "n_samp": len(keep),
        "Pxy_atm": m_pxy, "Pxy_se_atm": se_pxy,
        "mu_Pa_s": mu, "mu_se_Pa_s": mu_se,
        "T_mean_K": t_mean,
        "T_rejected": abs(t_mean - T0) > dT,
        "snr": abs(m_pxy) / se_pxy if se_pxy > 0 else math.inf,
        "drift_atm": drift_atm, "drift_flag": drift_flag,
    }


def combine_rate(rate, reps, args):
    """同档多重复合并: 按 1/SE^2 加权; 误差 = max(加权SE, 重复间散布/sqrt(n))。"""
    ok = [r for r in reps if not r["T_rejected"]]
    n_rejected = len(reps) - len(ok)
    if not ok:
        return {"rate": rate, "n_rep_total": len(reps), "n_rep_used": 0,
                "status": "T漂移剔除", "mu_Pa_s": math.nan, "mu_err_Pa_s": math.nan,
                "Pxy_atm": math.nan, "Pxy_se_atm": math.nan, "snr": math.nan,
                "T_mean_K": math.nan, "n_drift": 0,
                "n_samp": sum(r["n_samp"] for r in reps), "reps": reps}
    w = [1.0 / max(r["mu_se_Pa_s"], 1e-12) ** 2 for r in ok]
    wsum = sum(w)
    wmu = sum(wi * r["mu_Pa_s"] for wi, r in zip(w, ok)) / wsum
    wse = math.sqrt(1.0 / wsum)
    mus = [r["mu_Pa_s"] for r in ok]
    spread = 0.0
    if len(mus) > 1:
        m = _mean(mus)
        spread = math.sqrt(sum((v - m) ** 2 for v in mus) / (len(mus) - 1)) / math.sqrt(len(mus))
    err = max(wse, spread)
    # 加权 Pxy（报告用）
    pxy_ok = [r["Pxy_atm"] for r in ok]
    wpxy = sum(wi * r["Pxy_atm"] for wi, r in zip(w, ok)) / wsum
    se_pxy_equiv = err * rate / ATM2PA
    snr = abs(wpxy) / se_pxy_equiv if se_pxy_equiv > 0 else math.inf
    status = "可用" if snr >= 1.0 else "佐证(SNR<1)"
    n_drift = sum(1 for r in ok if r.get("drift_flag"))
    n_samp_ok = sorted(r["n_samp"] for r in ok)
    return {"rate": rate, "n_rep_total": len(reps), "n_rep_used": len(ok),
            "n_rejected": n_rejected, "status": status,
            "T_mean_K": _mean([r["T_mean_K"] for r in ok]),
            "mu_Pa_s": wmu, "mu_err_Pa_s": err,
            "Pxy_atm": wpxy, "Pxy_se_atm": se_pxy_equiv, "snr": snr,
            "n_drift": n_drift,
            "n_samp_range": (n_samp_ok[0], n_samp_ok[-1]) if n_samp_ok else (0, 0),
            "n_samp": sum(r["n_samp"] for r in reps), "reps": reps}


def plateau_decision(usable):
    """相邻档显著下降检验 + 单调性趋势检验。

    usable: 状态为"可用"的档位, 按 rate 升序。
    返回 (onset_rate 或 None, 相邻检验明细列表, monotonic, first_drop)。
    - onset: 首个 2σ 显著下降档位对的高档 → 稀化起始（权威裁决）
    - monotonic: 可用档全部相邻 Δmu 同号为正（单调递减、无一回升, ≥2 个
      区间）→ 稀化趋势警告。验证代理 FIX: 2σ 检验对欠采样单次重复档不
      稳健, 全负 Δ 序列本身就是稀化证据; first_drop = 首个递减区间的高档
    """
    tests = []
    onset = None
    deltas_pos = []
    first_drop = None
    for i in range(1, len(usable)):
        lo, hi = usable[i - 1], usable[i]
        delta = lo["mu_Pa_s"] - hi["mu_Pa_s"]
        thr = 2.0 * math.sqrt(lo["mu_err_Pa_s"] ** 2 + hi["mu_err_Pa_s"] ** 2)
        sig = delta > thr
        tests.append({"low": lo["rate"], "high": hi["rate"],
                      "delta_mPa_s": delta * 1000.0, "thr_mPa_s": thr * 1000.0,
                      "n_sigma": (delta / thr * 2.0) if thr > 0 else math.nan,
                      "significant": sig})
        deltas_pos.append(delta > 0)
        if delta > 0 and first_drop is None:
            first_drop = hi["rate"]
        if sig and onset is None:
            onset = hi["rate"]
    monotonic = len(deltas_pos) >= 2 and all(deltas_pos)
    return onset, tests, monotonic, first_drop


def loglog_slope(usable):
    """log10(mu) 对 log10(gammadot) 的最小二乘斜率 [/decade]。"""
    if len(usable) < 2:
        return math.nan
    xs = [math.log10(r["rate"]) for r in usable]
    ys = [math.log10(r["mu_Pa_s"]) for r in usable]
    mx, my = _mean(xs), _mean(ys)
    cov = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    var = sum((x - mx) ** 2 for x in xs)
    return cov / var if var > 0 else math.nan


# ---------------------------------------------------------------------------
# 报告
# ---------------------------------------------------------------------------
def _fmt_rate(r):
    if r >= 1e9 and r == int(r):
        return f"{r:.0e}".replace("+0", "").replace("e+", "e")
    return f"{r:g}"


def _fmt(x, nd=3):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "NaN"
    return f"{x:.{nd}f}"


def build_report(results, args, log_files):
    per_rate = results["per_rate"]
    onset = results["onset"]
    mu_dead = results["mu_dead"]
    slope = results["loglog_slope"]
    L = []
    L.append("# 死油黏度基准报告（SLLOD NEMD）")
    L.append("")
    L.append("- 生成时间: %s" % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    L.append("- 输入日志 (%d 个): %s" % (len(log_files), ", ".join(os.path.basename(p) for p in log_files)))
    L.append("- 统计参数: T0=%g K, dT=%.1f K, 瞬态丢弃=%.0f%%, 块数=%d" %
             (args.T0, args.dT, args.transient * 100, args.nblocks))
    L.append("- 公式: mu[Pa·s] = -<Pxy>[atm] × 101325 / gammadot[1/s]（1 Pa·s = 1000 cP）")
    L.append("")
    L.append("## 每档统计")
    L.append("")
    L.append("| gammadot[1/s] | 重复(用/总) | 样本数 | T均值[K] | Pxy加权[atm]±SE | SNR | mu[mPa·s]±误差 | 漂移 | 状态 |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for r in per_rate:
        L.append("| %s | %d/%d | %d | %.2f | %.2f±%.2f | %.1f | %s±%s | %d/%d | %s |" %
                 (_fmt_rate(r["rate"]), r["n_rep_used"], r["n_rep_total"], r["n_samp"],
                  r["T_mean_K"],
                  r["Pxy_atm"], r["Pxy_se_atm"], r["snr"],
                  _fmt(r["mu_Pa_s"] * 1000.0), _fmt(r["mu_err_Pa_s"] * 1000.0),
                  r.get("n_drift", 0), r["n_rep_used"], r["status"]))
    L.append("")
    L.append("注: 重复样本数范围（丢弃瞬态后, 逐重复 min–max）: %s" %
             "; ".join("%s: %d–%d" % (_fmt_rate(r["rate"]), r["n_samp_range"][0],
                                     r["n_samp_range"][1])
                       for r in per_rate if r["n_rep_used"] > 0))
    L.append("")
    L.append("## 相邻档显著性检验（下降判据: Δmu > 2·sqrt(SE_low²+SE_high²)）")
    L.append("")
    if results["adjacent_tests"]:
        L.append("| 档位对 | Δmu[mPa·s] | 判据[mPa·s] | σ数 | 结论 |")
        L.append("|---|---|---|---|---|")
        for t in results["adjacent_tests"]:
            L.append("| %s→%s | %.3f | %.3f | %.2f | %s |" %
                     (_fmt_rate(t["low"]), _fmt_rate(t["high"]), t["delta_mPa_s"],
                      t["thr_mPa_s"], t["n_sigma"], "显著下降" if t["significant"] else "不显著"))
    else:
        L.append("（可用档位不足 2 个，无法做相邻档检验）")
    L.append("")
    L.append("## 平台/稀化判定")
    L.append("")
    if onset is not None:
        L.append("- 稀化起始档: gammadot = %s 1/s（相邻档显著下降）" % _fmt_rate(onset))
    elif results["monotonic"]:
        L.append("- **单调递减稀化趋势警告**（无单对达 2σ，但可用档全部相邻 Δmu>0、≥2 个区间；")
        L.append("  2σ 检验对欠采样档不稳健，全负 Δ 序列本身就是稀化证据 —— 验证代理 FIX）")
        L.append("- 首降区间: gammadot = %s 1/s 起（mu_dead 仅取更低档位）" % _fmt_rate(results["first_drop"]))
    else:
        L.append("- 未检出显著下降: 全部可用档位处于牛顿平台（误差内一致）")
    L.append("- log-log 斜率: %.3f /decade（可用档: %s）" %
             (slope if not math.isnan(slope) else float("nan"),
              ", ".join(_fmt_rate(r["rate"]) for r in per_rate if r["status"] == "可用")))
    L.append("")
    under = [r for r in per_rate if r["n_rep_used"] > 0 and r["status"] == "可用" and
             r["rate"] in DESIGN_REPS and r["n_rep_used"] < DESIGN_REPS[r["rate"]]]
    if under:
        L.append("## 欠采样警告（设计重复数: 1e9×2 / 3e9×4 / 1e10×3 / 3e10×3）")
        L.append("")
        for r in under:
            L.append("- gammadot = %s: 实测 %d/设计 %d 次重复 → 误差可能低估，裁决前应补足"
                     % (_fmt_rate(r["rate"]), r["n_rep_used"], DESIGN_REPS[r["rate"]]))
        L.append("")
    L.append("## mu_dead 终值")
    L.append("")
    if mu_dead is not None:
        L.append("- **mu_dead = %.3f ± %.3f mPa·s**（= %.3f cP）" %
                 (mu_dead["mu_Pa_s"] * 1000.0, mu_dead["mu_err_Pa_s"] * 1000.0,
                  mu_dead["mu_Pa_s"] * 1000.0))
        L.append("- 平台档位: %s（1/SE² 加权平均）" %
                 ", ".join(_fmt_rate(r) for r in mu_dead["rates"]))
        if results["monotonic"] and onset is None:
            L.append("- 注: 本值为单调递减警告下的低率平台（稀化趋势存在，误差可能仍低估）")
    else:
        L.append("- 无可用平台档 → mu_dead 未判定")
    L.append("")
    L.append("## 文献对比（据实声明）")
    L.append("")
    L.append("- 文献目标值（混合规则估计，**非四组分混合物直接实测**，来源: 设计协议研究笔记，")
    L.append("  本脚本未独立复核）: mu_dead(350 K, 15 MPa) ≈ %.2f–%.2f mPa·s（Kendall-Monroe %.3f / "
             "Grunberg-Nissan %.3f ± G_ij 修正）" %
             (LIT_MU_DEAD_RANGE[0], LIT_MU_DEAD_RANGE[1], 0.728, 0.670))
    if mu_dead is not None:
        dev = (mu_dead["mu_Pa_s"] * 1000.0 - LIT_MU_DEAD_MID) / LIT_MU_DEAD_MID * 100.0
        L.append("- 本模拟 mu_dead = %.3f mPa·s → 相对文献中值 %.1f%%（偏差 %+.1f%%）" %
                 (mu_dead["mu_Pa_s"] * 1000.0, dev + 100.0, dev))
        if dev < -40.0:
            L.append("- **本模拟偏差超出 TraPPE-UA 已报道低估带（%s）**：论文须明示这一事实，"
                     "并以相对量 mu(x_CO2)/mu_dead 为核心观测量（同模板同盒同提取器，"
                     "比值对绝对偏差不敏感）" % LIT_TRA_PPE_BIAS)
    L.append("- TraPPE-UA 已知系统性低估烷烃黏度 %s（Payal 2012 / Messerly 2019 / JPCB 2019）；"
             "论文须以相对量 mu(x_CO2)/mu_dead 为核心并如实报告绝对偏差" % LIT_TRA_PPE_BIAS)
    L.append("")
    L.append("## 完整性声明")
    L.append("")
    L.append("本报告所有模拟数字均直接来自上述 LAMMPS 日志；无外推、无填补，NaN 表示数据缺失。")
    L.append("文献对比数字为混合规则估计值（非实测），来源未经本脚本独立核实。")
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
        description="从 LAMMPS 日志提取 SLLOD NEMD 黏度 → 控制台表 + Markdown 报告",
        epilog="日志切块契约见 cases/common/shear.template 的 BLOCK_START/BLOCK_END 标记")
    ap.add_argument("logs", nargs="+", help="LAMMPS 日志路径（支持通配符）")
    ap.add_argument("--gamma", nargs="+", type=float, default=None,
                    help="剪切率列表[1/s]: 无标记且文件名不含速率时的回退（单值或与日志一一对应）")
    ap.add_argument("--transient", type=float, default=0.25, help="瞬态丢弃比例（默认 0.25）")
    ap.add_argument("--nblocks", type=int, default=8, help="块平均块数（默认 8）")
    ap.add_argument("--T0", type=float, default=350.0, help="目标温度 K（默认 350）")
    ap.add_argument("--dT", type=float, default=3.5, help="温度容差 K（默认 3.5）")
    ap.add_argument("--out", default="results/visc_benchmark_report.md",
                    help="Markdown 报告输出路径（默认 results/visc_benchmark_report.md）")
    args = ap.parse_args(argv)

    # 通配符展开（Windows shell 不展开 glob）
    log_files = []
    for pat in args.logs:
        hits = sorted(glob.glob(pat)) or [pat]
        for h in hits:
            if not os.path.isfile(h):
                print("[error] 日志不存在: %s" % h)
                return 1
            log_files.append(h)

    # 解析全部日志 → 块
    blocks = []
    for f in log_files:
        bs = parse_log(f)
        if not bs:
            print("[warn] %s: 未解析到任何剪切数据块" % f)
            continue
        blocks.extend(bs)

    if not blocks:
        print("[error] 没有可用的剪切数据块")
        return 1

    # 补速率（无标记块: 文件名 → --gamma）
    gammas = args.gamma or []
    unrated = [b for b in blocks if b["gdot"] is None]
    rate_seen = {b["gdot"] for b in blocks if b["gdot"] is not None}
    for b in unrated:
        r = resolve_rate(b["file"])
        if r is None and len(gammas) == 1:
            r = gammas[0]
        if r is None:
            print("[error] %s: 无法确定剪切率（无 BLOCK 标记、文件名无速率、--gamma 未给出）" % b["file"])
            return 1
        b["gdot"] = r
    if gammas and rate_seen:
        missing = [g for g in gammas if g not in rate_seen and
                   all(abs(g - s) > 1e-9 * max(g, 1.0) for s in rate_seen)]
        if missing:
            print("[warn] --gamma 中的速率 %s 未在日志标记中出现，仅作无标记块回退" %
                  ", ".join(_fmt_rate(g) for g in missing))

    # 按速率分组 → 每档合并
    by_rate = {}
    for b in blocks:
        by_rate.setdefault(b["gdot"], []).append(b)
    per_rate = []
    for rate in sorted(by_rate):
        reps = [r for r in (analyze_block(b, args.transient, args.nblocks, args.T0, args.dT)
                            for b in by_rate[rate]) if r is not None]
        if not reps:
            print("[warn] gdot=%s: 所有块均无样本，跳过" % _fmt_rate(rate))
            continue
        per_rate.append(combine_rate(rate, reps, args))

    if not per_rate:
        print("[error] 没有可统计的档位")
        return 1

    # 平台判定 + mu_dead
    usable = [r for r in per_rate if r["status"] == "可用"]
    onset, tests, monotonic, first_drop = plateau_decision(usable)
    mu_dead = None
    if usable:
        # 平台上界 = 稀化起始（2σ 权威裁决）; 无 2σ 但单调递减 → 首降区间高档
        limit = onset if onset is not None else (first_drop if monotonic else None)
        plateau = [r for r in usable if limit is None or r["rate"] < limit]
        if plateau:
            w = [1.0 / max(r["mu_err_Pa_s"], 1e-12) ** 2 for r in plateau]
            wsum = sum(w)
            mu_dead = {
                "mu_Pa_s": sum(wi * r["mu_Pa_s"] for wi, r in zip(w, plateau)) / wsum,
                "mu_err_Pa_s": math.sqrt(1.0 / wsum),
                "rates": [r["rate"] for r in plateau],
            }
    slope = loglog_slope(usable)
    results = {"per_rate": per_rate, "adjacent_tests": tests, "onset": onset,
               "monotonic": monotonic, "first_drop": first_drop,
               "mu_dead": mu_dead, "loglog_slope": slope}

    # 报告 + JSON
    report = build_report(results, args, log_files)
    out_dir = os.path.dirname(os.path.abspath(args.out))
    os.makedirs(out_dir, exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write(report)
    json_path = os.path.splitext(args.out)[0] + ".json"
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(_sanitize({
            "params": {"T0_K": args.T0, "dT_K": args.dT,
                       "transient_frac": args.transient, "n_blocks": args.nblocks},
            "log_files": log_files,
            "per_rate": [{"rate": r["rate"], "n_rep_used": r["n_rep_used"],
                          "n_rep_total": r["n_rep_total"], "n_samp": r["n_samp"],
                          "Pxy_atm": r["Pxy_atm"], "Pxy_se_atm": r["Pxy_se_atm"],
                          "mu_Pa_s": r["mu_Pa_s"], "mu_err_Pa_s": r["mu_err_Pa_s"],
                          "snr": r["snr"], "status": r["status"], "n_drift": r["n_drift"],
                          "T_mean_K": [x["T_mean_K"] for x in r["reps"]]}
                         for r in per_rate],
            "adjacent_tests": tests, "onset_rate": onset,
            "monotonic_decreasing": monotonic, "first_drop_rate": first_drop,
            "mu_dead_Pa_s": mu_dead["mu_Pa_s"] if mu_dead else None,
            "mu_dead_err_Pa_s": mu_dead["mu_err_Pa_s"] if mu_dead else None,
            "mu_dead_cP": mu_dead["mu_Pa_s"] * 1000.0 if mu_dead else None,
            "loglog_slope_per_decade": slope,
            "integrity": "本文件所有模拟数字均来自真实 LAMMPS 日志；文献对比值为混合规则估计，未经独立核实",
        }), fh, ensure_ascii=False, indent=2)

    # 控制台表
    print("== SLLOD NEMD 黏度提取 == 日志 %d 个, 档位 %d 个" % (len(log_files), len(per_rate)))
    print("%-10s %6s %7s %8s %12s %6s %16s  %s" %
          ("gammadot", "reps", "n_samp", "T_mean", "Pxy±SE", "SNR", "mu±err[mPa·s]", "状态"))
    for r in per_rate:
        print("%-10s %3d/%-2d %7d %8.2f %9.2f±%.1f %6.1f %8.3f±%.3f  %s" %
              (_fmt_rate(r["rate"]), r["n_rep_used"], r["n_rep_total"], r["n_samp"],
               r["T_mean_K"],
               r["Pxy_atm"], r["Pxy_se_atm"], r["snr"],
               r["mu_Pa_s"] * 1000.0, r["mu_err_Pa_s"] * 1000.0, r["status"]))
    if onset is not None:
        print("稀化起始: gdot=%s 1/s（相邻档显著下降）; log-log 斜率 %.3f/decade" %
              (_fmt_rate(onset), slope))
    elif monotonic:
        print("单调递减稀化趋势警告（首降区间 %s 起，无单对达 2σ）; log-log 斜率 %.3f/decade" %
              (_fmt_rate(first_drop), slope))
    else:
        print("未检出显著下降（可用档位误差内一致）; log-log 斜率 %.3f/decade" % slope)
    if mu_dead is not None:
        print("mu_dead = %.3f ± %.3f mPa·s（平台档: %s）" %
              (mu_dead["mu_Pa_s"] * 1000.0, mu_dead["mu_err_Pa_s"] * 1000.0,
               ", ".join(_fmt_rate(r) for r in mu_dead["rates"])))
    else:
        print("mu_dead: 未判定（无可用平台档）")
    print("报告: %s" % args.out)
    print("JSON: %s" % json_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
