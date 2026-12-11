#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gk_analyze.py —— 死油 Green-Kubo 黏度后处理（据实原则：只算不编）

输入：cases/common/gk_dead.template 生成的 fix ave/correlate 输出（gk1/gk2 文件）。
文件格式（LAMMPS 2024.08.29 实测，勿凭旧版文档猜）：
  · 前 3 行 '#' 注释头；第 3 行为列名 Index TimeDelta Ncount <5 分量相关值>
  · 之后每 Nfreq 步追加一个"快照块"：1 行标记（Timestep Nrepeat）+ Nrepeat 行数据
  · 数据列（8 列）：Index(1..Nrepeat), TimeDelta(0..Nrepeat-1), Ncount, C1..C5 [atm²]
  · Ncount(lag) = S + 1 - lag（S = 写盘时刻的步数）：自 t=0 起全时程原点对的运行平均，
    即内部实现为"逐步原点"的运行平均，并非每窗口一个样本
  · 取最后一个快照块 = 统计最足（运行平均随 S 单调累积）

算法：
  Cm(t)  = 5 个独立分量（Pxy, Pxz, Pyz, (Pxx-Pyy)/2, (Pyy-Pzz)/2）的相关函数平均
  S(t)   = 梯形积分 ∫0^t Cm dt [atm²·fs]
  η[Pa·s] = V[Å³] × S × 1.4777e-15 / (k_BT[kcal/mol])，k_B = 0.001987204 kcal/mol/K
可选指数尾拟合（--t0 --t1）：ln C = ln A - t/τ 线性回归 → 补尾 η_tail = A·τ [Pa·s]，
  给出 η_total = η(t0) + η_tail（A、τ、拟合区间一并打印，供人工判读平台）。

纪律提醒（写入 README/论文方法节）：
  · 运行积分 S(t) 的平台之后噪声按 √t 增长——严禁取窗口末端值当结果；
  · 平台不明显时用指数尾拟合补尾，并把拟合区间/参数写进报告；
  · 多副本按 Ncount 加权平均（本脚本 --files 多文件即自动加权）。

用法：
  python gk_analyze.py --files gk_dead_r1.gk2.dat gk_dead_r2.gk2.dat \
      --V 128000 --T 350 --t0 5 --t1 30
  # 注：--V 用 NPT 标定后的实际生产体积；不加 --t0/--t1 则只出积分表
"""

import argparse
import math

KB_KCAL = 0.001987204  # kcal/mol/K（LAMMPS units real）
PS_TO_FS = 1000.0
PA_S_PREFAC = 1.4777e-15  # η[Pa·s] = V[Å³] × S[atm²·fs] × 1.4777e-15 / (k_BT[kcal/mol])


# ---------------------------------------------------------------------------
def parse_gk(path):
    """解析 ave/correlate 输出，返回最后一个快照块 (td_fs, ncount, C5col)。

    td_fs: 时间差数组 [fs]；ncount: 各 lag 的样本数；C5col: 5 列相关 [atm²]。
    """
    lines = [ln for ln in open(path, encoding="utf-8", errors="replace")
             if ln.strip() and not ln.startswith("#")]
    blocks, cur = [], None
    for ln in lines:
        tok = ln.split()
        if len(tok) == 2:            # 块标记行：Timestep Nrepeat
            if cur is not None:
                blocks.append(cur)
            cur = []
        elif cur is not None:
            cur.append([float(x) for x in tok])
    if cur is not None:
        blocks.append(cur)
    if not blocks:
        raise ValueError(f"{path}: 未解析到任何快照块")
    rows = blocks[-1]
    if not rows or len(rows[0]) < 8:
        raise ValueError(f"{path}: 数据列不足 8 列（Index TimeDelta Ncount C1..C5），"
                         f"实际 {len(rows[0]) if rows else 0}")
    td = [r[1] for r in rows]
    nc = [r[2] for r in rows]
    C = [[r[3 + k] for r in rows] for k in range(5)]  # 5 分量 × lag
    return td, nc, C


# ---------------------------------------------------------------------------
def combine(parsed_list):
    """多副本按 Ncount 加权平均（每个 lag 独立加权）。要求各文件窗口一致。"""
    td0 = parsed_list[0][0]
    n = len(td0)
    for td, _, _ in parsed_list[1:]:
        if len(td) != n or any(abs(a - b) > 1e-9 for a, b in zip(td, td0)):
            raise ValueError("副本文件窗口不一致，不能合并（gk1 与 gk2 请分开分析）")
    nc_w = [0.0] * n
    C_w = [[0.0] * n for _ in range(5)]
    for _, nc, C in parsed_list:
        for j in range(n):
            w = nc[j]
            if w <= 0:
                continue
            nc_w[j] += w
            for k in range(5):
                C_w[k][j] += w * C[k][j]
    for j in range(n):
        if nc_w[j] > 0:
            for k in range(5):
                C_w[k][j] /= nc_w[j]
    return td0, nc_w, C_w


# ---------------------------------------------------------------------------
def running_integral(td, Cm, dt_md):
    """梯形积分 S(t) [atm²·fs]。dt = 相邻 lag 间隔 × MD 时间步长 dt_md。"""
    dt = (td[1] - td[0]) * dt_md
    S = [0.0] * len(Cm)
    for i in range(1, len(Cm)):
        S[i] = S[i - 1] + 0.5 * (Cm[i - 1] + Cm[i]) * dt
    return S, dt


# ---------------------------------------------------------------------------
def exp_tail_fit(td, Cm, t0, t1, dt_md):
    """对 [t0, t1] (ps) 区间做 ln C = ln A - t/τ 线性回归。

    Returns: (A, tau_fs, r2, x_fit, y_fit) 或 None（区间无效/非正 C）。
    """
    xs, ys = [], []
    for t, c in zip(td, Cm):
        if t0 <= t * dt_md / PS_TO_FS <= t1 and c > 0:
            xs.append(t * dt_md / PS_TO_FS)
            ys.append(math.log(c))
    if len(xs) < 3:
        return None
    n = len(xs)
    xm = sum(xs) / n
    ym = sum(ys) / n
    sxx = sum((x - xm) ** 2 for x in xs)
    sxy = sum((x - xm) * (y - ym) for x, y in zip(xs, ys))
    if sxx <= 0:
        return None
    b = sxy / sxx                      # -1/τ [1/ps]
    a = ym - b * xm
    if b >= 0:                         # 衰减方向错误：区间在噪声区
        return None
    tau_ps = -1.0 / b
    yhat = [a + b * x for x in xs]
    ss_res = sum((y - yh) ** 2 for y, yh in zip(ys, yhat))
    ss_tot = sum((y - ym) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return math.exp(a), tau_ps * PS_TO_FS, r2, xs, ys


# ---------------------------------------------------------------------------
def eta_pas(V, T):
    """前因子：η[Pa·s] = 该因子 × S[atm²·fs]。"""
    return V * PA_S_PREFAC / (KB_KCAL * T)


# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description="死油 Green-Kubo 黏度后处理（只算不编）")
    ap.add_argument("--files", nargs="+", required=True, help="gk1/gk2 输出文件（多文件=多副本，按 Ncount 加权）")
    ap.add_argument("--V", type=float, required=True, help="生产体积 [Å³]（NPT 标定后的实际值）")
    ap.add_argument("--T", type=float, default=350.0, help="温度 [K]")
    ap.add_argument("--dt", type=float, default=1.0, help="MD 时间步长 [fs]（TimeDelta 是步数，须乘 dt 换算成时间）")
    ap.add_argument("--t0", type=float, default=None, help="指数尾拟合起点 [ps]")
    ap.add_argument("--t1", type=float, default=None, help="指数尾拟合终点 [ps]")
    args = ap.parse_args(argv)

    parsed = [parse_gk(p) for p in args.files]
    td, nc, C = combine(parsed)
    Cm = [sum(C[k][j] for k in range(5)) / 5.0 for j in range(len(td))]
    S, dt = running_integral(td, Cm, args.dt)
    fac = eta_pas(args.V, args.T)

    print(f"# 文件: {', '.join(args.files)}  副本数: {len(parsed)}")
    print(f"# V = {args.V:.0f} A^3, T = {args.T:.0f} K, 前因子 = {fac:.4e} Pa·s/(atm²·fs)")
    print(f"# 窗口 = {td[-1] * args.dt / PS_TO_FS:.0f} ps, dt = {dt:.1f} fs, C(0) 5分量 = "
          + " ".join(f"{C[k][0]:.1f}" for k in range(5)) + " atm^2")
    print("#   t[ps]      S[atm²·fs]   η[mPa·s]   Ncount   5分量均值C[atm²]")
    checkpoints = [0.5, 1, 2, 5, 10, 20, 30, 50, 80, 100, 200]
    for t_ps in checkpoints:
        j = int(round(t_ps * PS_TO_FS / dt))
        if j >= len(td):
            break
        print(f"  {t_ps:7.1f}   {S[j]:12.4e}  {fac * S[j] * 1000:10.3f}  {nc[j]:8.0f}  {Cm[j]:12.2f}")

    if args.t0 is not None and args.t1 is not None:
        fit = exp_tail_fit(td, Cm, args.t0, args.t1, args.dt)
        if fit is None:
            print("# 尾拟合失败：区间内非正 C 或衰减方向错误（区间在噪声区），换 --t0/--t1")
        else:
            A, tau_fs, r2, _, _ = fit
            j0 = int(round(args.t0 * PS_TO_FS / dt))
            eta_plateau = fac * S[j0]
            eta_tail = fac * A * tau_fs
            print(f"# 尾拟合 [{args.t0}-{args.t1}] ps: A = {A:.2f} atm², τ = {tau_fs/PS_TO_FS:.2f} ps, r² = {r2:.3f}")
            print(f"# η(t0={args.t0} ps) = {eta_plateau*1000:.3f} mPa·s, 补尾 = {eta_tail*1000:.3f} mPa·s")
            print(f"# η_total = {(eta_plateau+eta_tail)*1000:.3f} mPa·s（平台+指数尾；是否采纳由平台判读决定）")
    print("# 注意：S(t) 平台后的增长是噪声的 √t 发散，不是物理；请以平台/拟合值为准。")


if __name__ == "__main__":
    main()
