#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# analyze_decomp_ke.py —— 从 probe_verify_1nsb_final.data 终态速度精确算
#   刚体转动动能 KE_rot_rigid（N2×465 + 甲苯环×42）与预期约束位力 −(2/3)KE_rot/V，
#   并与 run 0 分解探针的 c_p_fixv 打印值对比（据实原则，2026-10-24）。
# 用法: python3 analyze_decomp_ke.py <final.data 路径>
import sys

KB    = 1.98720425864e-3          # kcal/mol/K
K2P   = 4184.0 / 6.02214076e23 / 1.01325e-25   # kcal/mol -> atm*Angstrom^3 (68568.3)
MVV2E = 2390.06                   # LAMMPS real 单位换算: kcal/mol = (g/mol)*(A/fs)^2 * 2390.06
VSC   = MVV2E**0.5                # 速度缩放: v[kcal 口径] = v_file[A/fs] * sqrt(2390.06)
RIGID_TYPES = (9, 10, 11, 15)     # N2: 9,15; 甲苯环: 10,11
N2_TYPES    = (9, 15)
TOL_TYPES   = (10, 11)

def inv3(m):
    # 3x3 逆矩阵（纯 python，无 numpy 依赖）；det 阈值处理线性刚体（N2，I 奇异）
    [[a,b,c],[d,e,f],[g,h,i]] = m
    det = a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)
    tr = abs(a)+abs(e)+abs(i)
    if tr < 1e-30 or abs(det) < 1e-12*max(tr,1e-30)**3:
        return None
    A = e*i-f*h; B = -(d*i-f*g); C = d*h-e*g
    D = -(b*i-c*h); E = a*i-c*g; F = -(a*h-b*g)
    G = b*f-c*e; H = -(a*f-c*d); I = a*e-b*d
    return [[A/det, D/det, G/det],[B/det, E/det, H/det],[C/det, F/det, I/det]]

def parse_data(path):
    lines = open(path).read().splitlines()
    n = {}; box = {}; masses = {}
    atoms = {}   # id -> [mol, type, m, x, y, z]
    vel = {}     # id -> [vx, vy, vz]
    i = 0
    while i < len(lines):
        ln = lines[i].strip()
        if ln.endswith(' atoms'):    n['atoms']    = int(ln.split()[0])
        elif ln.endswith(' bonds'):  n['bonds']    = int(ln.split()[0])
        elif ln.endswith(' angles'): n['angles']   = int(ln.split()[0])
        elif ln.endswith(' dihedrals'): n['dihedrals'] = int(ln.split()[0])
        elif 'xlo xhi' in ln: box['xlo'], box['xhi'] = float(ln.split()[0]), float(ln.split()[1])
        elif 'ylo yhi' in ln: box['ylo'], box['yhi'] = float(ln.split()[0]), float(ln.split()[1])
        elif 'zlo zhi' in ln: box['zlo'], box['zhi'] = float(ln.split()[0]), float(ln.split()[1])
        elif ln.startswith('Masses'):
            i += 1
            while i < len(lines):
                p = lines[i].split()
                if not p:
                    i += 1; continue
                if len(p) != 2:
                    break
                masses[int(p[0])] = float(p[1]); i += 1
            continue
        elif ln.startswith('Atoms'):
            i += 1
            while i < len(lines):
                p = lines[i].split()
                if not p:
                    i += 1; continue
                if len(p) < 7:
                    break
                aid = int(p[0]); mol = int(p[1]); t = int(p[2])
                x, y, z = float(p[4]), float(p[5]), float(p[6])
                atoms[aid] = [mol, t, masses[t], x, y, z]; i += 1
            continue
        elif ln.startswith('Velocities'):
            i += 1
            while i < len(lines):
                p = lines[i].split()
                if not p:
                    i += 1; continue
                if len(p) != 4:
                    break
                vel[int(p[0])] = [float(p[1])*VSC, float(p[2])*VSC, float(p[3])*VSC]; i += 1
            continue
        i += 1
    return n, box, atoms, vel

def cross(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]

def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]

def main():
    path = sys.argv[1]
    n, box, atoms, vel = parse_data(path)
    assert len(atoms) == n['atoms'] and len(vel) == n['atoms'], \
        f"atom/vel 数不一致: {len(atoms)}/{len(vel)} vs {n['atoms']}"
    Lx, Ly, Lz = box['xhi']-box['xlo'], box['yhi']-box['ylo'], box['zhi']-box['zlo']
    V = Lx*Ly*Lz
    print(f"== 数据文件: {path}")
    print(f"== box: Lx={Lx} Ly={Ly} Lz={Lz:.6f}  V={V:.4f} A^3  (write_data 头: V=337618.72)")

    # 分子分组
    mols = {}
    for aid, a in atoms.items():
        mols.setdefault(a[0], []).append(aid)
    print(f"== 分子数: {len(mols)}（预期 465 N2 + 82 CO2 + 127 油 + 42 甲苯 = 716）")

    ke_all = 0.0
    for aid, v in vel.items():
        m = atoms[aid][2]
        ke_all += 0.5*m*dot(v, v)

    # 刚体分组: N2 = 分子全部原子 ∈ {9,15} 且 3 原子; 甲苯环 = 分子内 {10,11} 原子(6 个)
    bodies = []   # (species, [atom_ids])
    for mid, ids in mols.items():
        ts = [atoms[i][1] for i in ids]
        if all(t in N2_TYPES for t in ts) and len(ts) == 3:
            bodies.append(('N2', ids))
        else:
            ring = [i for i in ids if atoms[i][1] in TOL_TYPES]
            if len(ring) == 6:
                bodies.append(('TOL', ring))
    n_n2 = sum(1 for s,_ in bodies if s == 'N2')
    n_tol = sum(1 for s,_ in bodies if s == 'TOL')
    print(f"== 刚体数: N2={n_n2} (预期465), 甲苯环={n_tol} (预期42)")

    ke_rot = {'N2': 0.0, 'TOL': 0.0}
    ke_tr  = {'N2': 0.0, 'TOL': 0.0}
    ke_rig = 0.0
    rel_rig_err = 0.0
    for sp, ids in bodies:
        M = sum(atoms[i][2] for i in ids)
        R = [0.0, 0.0, 0.0]; Vc = [0.0, 0.0, 0.0]
        for i in ids:
            m = atoms[i][2]
            for k in range(3):
                R[k] += m*atoms[i][3+k]/M
                Vc[k] += m*vel[i][k]/M
        kro = 0.0; L = [0.0, 0.0, 0.0]; I = [[0.0]*3 for _ in range(3)]
        for i in ids:
            m = atoms[i][2]
            dr = [atoms[i][3+k]-R[k] for k in range(3)]
            dv = [vel[i][k]-Vc[k] for k in range(3)]
            kro += 0.5*m*dot(dv, dv)
            L = [L[k]+m*cross(dr, dv)[k] for k in range(3)]
            r2 = dot(dr, dr)
            for p in range(3):
                for q in range(3):
                    I[p][q] += m*((r2 if p == q else 0.0) - dr[p]*dr[q])
        # omega = I^-1 L; KE_rot_I = 0.5 omega.I.omega（刚性一致性检验）
        # 仅对甲苯环做: N2 为严格线性刚体(2 转动自由度), I 天生奇异, 该检验不适定
        Ii = inv3(I)
        kro_I = None
        if sp == 'TOL':
            trI = abs(I[0][0])+abs(I[1][1])+abs(I[2][2])
            if Ii is None or trI > 2000.0:
                # I 奇异或环跨越周期边界(trI 异常放大): 检验不适定, 跳过
                pass
            else:
                w = [sum(Ii[p][q]*L[q] for q in range(3)) for p in range(3)]
                kro_I = 0.5*sum(w[p]*sum(I[p][q]*w[q] for q in range(3)) for p in range(3))
                rel = abs(kro_I-kro)/kro if kro > 0 else 0.0
                rel_rig_err = max(rel_rig_err, rel)
        ke_rot[sp] += kro
        ke_tr[sp]  += 0.5*M*dot(Vc, Vc)
        ke_rig     += 0.5*sum(atoms[i][2]*dot(vel[i], vel[i]) for i in ids)

    ke_rot_tot = ke_rot['N2'] + ke_rot['TOL']
    ke_tr_tot  = ke_tr['N2'] + ke_tr['TOL']
    print(f"== 刚性一致性（KE_rot 线速度法 vs I^-1L 法最大相对差）: {rel_rig_err:.2e}")

    T_frame = 347.998
    def kt(x, T=T_frame): return x/(KB*T)
    print("== KE 分解（kcal/mol; 括注 kT@347.998）==")
    print(f"  KE_rot N2    = {ke_rot['N2']:.3f}  ({kt(ke_rot['N2']):.1f} kT, 预期 ~465 kT)")
    print(f"  KE_rot TOL   = {ke_rot['TOL']:.3f}  ({kt(ke_rot['TOL']):.1f} kT, 预期 ~63 kT)")
    print(f"  KE_rot rigid = {ke_rot_tot:.3f}  ({kt(ke_rot_tot):.1f} kT)")
    print(f"  KE_tr rigid  = {ke_tr_tot:.3f}  ({kt(ke_tr_tot):.1f} kT)")
    print(f"  N2 rot/tr 比 = {ke_rot['N2']/ke_tr['N2']:.4f}（刚性线型平衡值 2/3=0.6667）")
    print(f"  KE_rigid 原子和 = {ke_rig:.3f}（rot+tr 交叉检验: {ke_rot_tot+ke_tr_tot:.3f}）")
    print(f"  KE_all (全 3548 原子) = {ke_all:.3f}  ({kt(ke_all):.1f} kT)")

    # 与复跑日志末行 c_p_kin=387.49779 交叉核对
    Pkin_check = (2.0/3.0)*ke_all*K2P/V
    print(f"== 交叉核对: 由速度算 Pkin=(2/3)KE/V = {Pkin_check:.5f} atm vs 日志末行 c_p_kin=387.49779")

    # 预期约束位力 −(2/3)KE_rot_rigid/V（迹平均，与 LAMMPS compute pressure fix 标量同口径）
    Prot = (2.0/3.0)*ke_rot_tot*K2P/V
    print(f"== 预期 rigid 约束位力压强 −(2/3)KE_rot_rigid/V = -{Prot:.3f} atm（迹平均标量口径）")
    print(f"   参考: 复跑日志末行 c_p_fixv(标量) = -377.46188 atm; 窗口均值 -349.20±26.31")
    print(f"   若 fix 位力仅=约束位力, run 0 段A c_fixv 应≈ -{Prot:.2f} atm")
    print(f"   差值 (377.46-{Prot:.2f}) = {377.46188-Prot:.2f} atm ← 非约束成分")
    print("== DONE ==")

if __name__ == '__main__':
    main()
