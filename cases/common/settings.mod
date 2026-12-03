# =====================================================================
# settings.mod —— 公共设置（所有 in.* 脚本首行 include 本文件）
# 定位：统一 units / atom_style / pair / bond / angle / dihedral / kspace / neighbor
# 力场出处见 ../forcefield/ff_params.md；所有未确证数值标注 [待补]
# 单位体系：units real（能量 kcal/mol，长度 Å，时间 fs，温度 K，压力 atm，电荷 e）
# =====================================================================

# ---------- 基础单位与原子格式 ----------
units           real
atom_style      full            # 分子式：molecule-ID + type + charge + xyz

# ---------- 并行：OpenMP 多核 ----------
package         omp 4

# ---------- 边界条件（由各模板用 boundary 覆盖） ----------
boundary        p p p

# ---------- 力场：LJ 截断 + 长程库仑（Ewald） ----------
pair_style      lj/cut/coul/long/omp 12.0 12.0

bond_style      harmonic
angle_style     harmonic
dihedral_style  opls

# ---------- 1-2/1-3/1-4 排除 ----------
special_bonds   lj/coul 0.0 0.0 0.0

# ---------- kspace 由模板按边界设置（p p f 用 slab 校正，p p p 用标准） ----------

# ---------- 邻居列表 ----------
neighbor        2.0 bin
neigh_modify    every 1 delay 0 check yes

# ---------- 时间步与输出（提示性，实际在模板中定义） ----------
# 建议 timestep = 1.0 fs（含 fix rigid 刚体水/N2/甲苯环）
# 刚性约束（v3 最终方案，见 smoke_test.in 头注释与三段流程）：
#   group rigid_g type 3 4 9 10 11 15 16（水+N2+甲苯环；甲基 6 保持柔性）
#   fix rigid_all rigid_g rigid/nve/small molecule（每分子一刚体）
#   弃用 fix shake（本版本单实例限制；N2 星形簇 N-d-N=180° 动力学必崩；水四点簇
#   6 约束 shake 角约束不收敛——实测 H-O-H 漂移 0.3–3°、minimize 形变后卡 ~97°）。
#   minimize 前必须先 setforce 冻结 rigid_g（本版本 minimize 不保持 fix rigid，
#   实测水 O-H 0.9572→0.9833 Å 形变冻结），再 fix move linear 0 0 0 冻结软化，
#   最后才定义 fix rigid 起跑，见 smoke_test.in。
