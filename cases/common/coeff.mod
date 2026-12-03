# =====================================================================
# coeff.mod —— 力场系数（pair/bond/angle/dihedral），units real
# 与 forcefield/ff_params.md 严格一致；在 read_data 之后 include
# 混合规则：Lorentz-Berthelot 算术平均（TraPPE 系约定，Potoff & Siepmann 2001）
# 类型 10–14 为芳香甲苯/方解石（[待补：文献]）；类型 15–16 为本次 Phase 0 升级：
#   15 N_d = TraPPE 三中心 N2 质心虚点（Potoff & Siepmann 2001, AIChE J 47:1676）
#   16 O_M = TIP4P/2005 M 虚点（Abascal & Vega 2005, J. Chem. Phys. 123:234505）
# 注意：新版 data 文件为 16 类型；旧 14 类型 data（如 write_data 产出的
#   dead_oil_npt.data）需 read_data ... extra/atom/types 2 才可配本文件使用
# =====================================================================

pair_modify     mix arithmetic

# ---- LJ 对角线（交叉项由算术混合自动生成）----
pair_coeff      1 1 0.000184 3.302    # Si  (ClayFF) [待补]
pair_coeff      2 2 0.155350 3.166    # Oq  (ClayFF) [待补]
pair_coeff      3 3 0.185207 3.1589   # Ow  (TIP4P/2005, 93.2K; Abascal & Vega 2005 JCP 123:234505)
pair_coeff      4 4 0.0      0.0      # Hw  (无 LJ)
pair_coeff      5 5 0.091400 3.95     # C2  (TraPPE-UA CH2, 46K) [待补]
pair_coeff      6 6 0.194800 3.75     # C3  (TraPPE-UA CH3, 98K) [待补]
pair_coeff      7 7 0.053700 2.80     # C   (TraPPE CO2, 27K) [待补]
pair_coeff      8 8 0.157000 3.05     # Oc  (TraPPE CO2, 79K) [待补]
pair_coeff      9 9 0.071500 3.31     # N   (TraPPE N2, 36K; Potoff & Siepmann 2001)
pair_coeff      10 10 0.100400 3.695  # C_arH (TraPPE-UA 芳香 CH, 50.5K) [待补]
pair_coeff      11 11 0.041700 3.880  # C_ar  (TraPPE-UA 芳香 C, 21K) [待补]
pair_coeff      12 12 0.050000 3.220  # Ca   (ClayFF 方解石) [待补]
pair_coeff      13 13 0.148000 3.350  # C_c  (ClayFF 碳酸根 C) [待补]
pair_coeff      14 14 0.155000 3.166  # O_c  (ClayFF 碳酸根 O) [待补]
pair_coeff      15 15 0.0      0.0    # N_d (TraPPE N2 质心虚点：无 LJ，仅载 q=+0.964)
pair_coeff      16 16 0.0      0.0    # O_M (TIP4P/2005 M 虚点：无 LJ，仅载 q=-1.1128)

# ---- 键（harmonic；类型 1/8/9 所在分子由 fix rigid 刚体化，系数仅作占位）----
bond_coeff      1 450.0 0.9572        # 水 O-H（fix rigid 刚体化）
bond_coeff      2 260.0 1.540         # 烷烃 C-C
bond_coeff      3 800.0 1.160         # CO2 C=O（柔性谐波）
bond_coeff      4 800.0 1.100         # N2 N-N（数据文件未使用，保留占位；N-N 1.10 Å 由刚体维持）
bond_coeff      5 469.0 1.400         # 芳香环 C_ar-C_ar [待补]
bond_coeff      6 260.0 1.540         # 芳香 C_ar-CH3 [待补]
bond_coeff      7 800.0 1.280         # 碳酸根 C-O（柔性谐波）[待补]
bond_coeff      8 800.0 0.550         # N_dummy-N（TraPPE N2 三中心；fix rigid 恒中点）
bond_coeff      9 450.0 0.1546        # O-M（TIP4P/2005 虚点；fix rigid）

# ---- 角（harmonic）----
angle_coeff     1 55.0 104.52         # 水 H-O-H（fix rigid 刚体化）
angle_coeff     2 62.1 114.0          # 烷烃 C-C-C
angle_coeff     3 500.0 180.0         # CO2 O-C-O（近线性，柔性谐波）
angle_coeff     4 63.0 120.0          # 芳香环 C-C-C [待补]（环入刚体后几何由刚体维持）
angle_coeff     5 63.0 120.0          # 甲基-C_ar-C_arH [待补]
angle_coeff     6 120.0 120.0         # 碳酸根 O-C-O [待补]
angle_coeff     7 55.0 52.26          # 水 H-O-M（TIP4P/2005 M 在角平分线；fix rigid）
angle_coeff     8 500.0 180.0         # N-d-N（TraPPE N2 线性；fix rigid，N-N=2×0.55 Å）

# ---- 二面角（opls）----
dihedral_coeff  1 1.740 -0.157 0.279 0.0   # 烷烃 C-C-C-C [待补]
