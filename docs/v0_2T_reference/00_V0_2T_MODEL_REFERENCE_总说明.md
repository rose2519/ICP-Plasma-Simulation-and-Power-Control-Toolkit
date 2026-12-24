# v0 双温度（2T）模型实现整理（只读参考）

> 整理日期：2026-12-21　｜　来源：`v0/10_NonLTE_Study/`、`v0/15_2T_Autonomous_Development/`、`docs/VERSION_HISTORY.md` 附录 B
> 性质：纯只读整理，没有修改 `v0/` 下任何文件。文中所有路径均相对 `D:\Research\01_Fluent_ICP_Project`。
> 用途：给接手/参考的人快速看懂"v0 里到底怎么做的双温、做到哪一步、卡在哪、代码和数据在哪"。

---

## 0. 一句话结论

v0 里的双温模型实际做过**两代实现**，都建立在 LTE 基线（E19，30 kW 单温）之上，共用同一套思路：

- **重粒子温度 Th = Fluent 原生 `C_T`**，原生能量方程保留；
- **焦耳热 q_J 先 100% 沉积给电子**，重粒子方程里的焦耳热源 `energy_Joule` 改为只返回电子—重粒子交换项 **Q_eh**；
- **电子温度 Te 由新增方程求解**（能量交换 `Q_eh = (3 m_e/m_h)·n_e·k_B·(Te−Th)·(ν_ei+ν_en)`，电导率 σ 用 Te 查表/闭合）。

| 代际 | 时间 | 目录 | 载体 | 状态 |
|---|---|---|---|---|
| **第一版（UDM 伪时间近似）** | 2026-11-23 ~ 11-24 | `v0/10_NonLTE_Study/` | Te 存 `UDM21`，`DEFINE_ADJUST` 里逐单元半隐式推进 | 已跑通 TC06–TC08（80 步），**是稳态近似，不是 PDE 解** |
| 第一版·UDS2 真 PDE 尝试 | 2026-11-23 ~ 11-24 | `v0/10_NonLTE_Study/06_Test_Cases/TC11–TC22` | Te 存 `UDS2` + 真 source | **未打通**（`TWO_T_ENABLE=1`+真 source 必 SIGSEGV），已止损 |
| **第二版（M1 重建，UDS2 真 PDE）** | 2026-11-27 ~ 12-02 | `v0/15_2T_Autonomous_Development/` | `UDS2 = φ = (5/2)n_e k_B Te/ρ`，Fluent 原生 UDS 方程求解 | Gate A/B/C 通过；Gate D/E 长跑（f8/f9/f11）**30 kW 闭环熄火**，根因追到 UDS2 变量定义结构性缺陷，**未完成** |

**重要口径**：v0 的 2T **从未获得可信的 30 kW 稳态**，最终停在"2T 框架可跑，但 UDS2 变量选择（φ 里捆绑了 n_e）导致冷区 Te 反算病态、气体能量通路退化"。`docs/VERSION_HISTORY.md` 附录 B 明确标注"不计入 v0.x，属于 v2 路线预研"。

---

## 1. 第一版：UDM21 + DEFINE_ADJUST 伪时间推进（`10_NonLTE_Study`）

### 1.1 思路（设计文档：`v0/10_NonLTE_Study/03_Minimal_2T_Model/model_design_v1.md`）

- 变量：`Th = C_T`（Fluent 原生能量方程）；`Te` 存 `UDM21`；`n_e` 由 Saha(Te) 代数给出；σ 用 `air_electrical_conductivity_0_1atm(Te)`（即把原 LTE 表自变量从 Th 换成 Te）。
- 能量通路：
  - `q_J = 0.5·ω²·σ(Te)·|A|²`，写在 `UDM7`（真值）/`UDM20`（限幅值）；
  - q_J **100% 进电子**：ADJUST 推进 Te 时消耗 `UDM20`；
  - 重粒子只从 `energy_Joule` 拿到 `UDM22 = Q_eh`；
  - 电子净源 `S_e = q_J − Q_eh − Q_LOSS_FRAC·q_J`。
- 为什么不用 UDS2：当时（11-23）UDS2 挂载写错层级、探测函数未定义，误判成 "PyFluent schema 缓存不可绕过"（E02，后续 E12 已推翻），于是改用 UDM21 载体。

### 1.2 实际求解的方程（稳态极限）

```
∇·(k_e ∇Te) + q_J − H·(Te − Th) = 0      （手写面邻居扩散 + 交换）
```
**没有**电子焓对流 `∇·(ρ u h_e)`，也**不进 Fluent 残差/收敛判据**，所以 `14_Physics_Audit/A_TWO_T_PHYSICS_AUDIT.md` 的判决是："最小可行 2T 稳态近似，不能称为完整电子能量方程已求解"。

### 1.3 核心公式与代码位置（`v0/10_NonLTE_Study/04_UDF_Source/`）

| 项 | 公式 / 实现 | 文件 |
|---|---|---|
| 交换系数 | `H = (3 m_e/m_h)·n_e·k_B·(ν_ei+ν_en)`，`m_h = 14.5 amu` | `nonlte_2t_core.c:117-137` |
| 库仑碰撞 | `ν_ei = 2.91e-6·ne[cm⁻³]·lnΛ / Te[eV]^1.5`，`lnΛ = max(2, 23 − ln(sqrt(ne_cm3)/Te_eV))` | `nonlte_2t_core.c:105-127` |
| 电子-中性碰撞 | `ν_en = n_gas·σ_en·v_th`，`n_gas = p/(k_B T)`，`σ_en = 1e-19 m²`，`v_th = sqrt(8k_BTe/πm_e)` | `nonlte_2t_core.c:129-132` |
| K→eV 换算 | `NL_K_TO_EV = NL_KB/NL_ECHARGE`（**E11 修复的坑**，见 §4） | `nonlte_2t_core.c:36` |
| Saha 电子密度 | `ne²/(n_tot−ne)=S(Te)`，`E_ion=14 eV`，`g_ratio=2`，`p=10132.5 Pa` | `nonlte_2t_core.c:93-102` |
| 电子热导 | `k_e = (5/2)·ne·k_B·(k_BTe/m_e)·τ_e`，`τ_e = 1/(ν_ei+ν_en)` | `nonlte_2t_core.c:143-159` |
| 逐步扩散系数 | `Dsum = Σ coef_j`，`Dsrc = Σ coef_j·Te_nb`，`coef = 0.5(k_c+k_nb)·A/(dist·V)` | `nonlte_2t_core.c:239-305` |
| Te 推进（半隐式） | `a = ω(H+Dsum)/C_num`；`Te_new = [Te + ω(q_J+Dsrc+H·Th)/C_num]/(1+a)`，`C_num=1e6`，`ω=0.5` | `nonlte_2t_core.c:321-364` |
| 重粒子能量源 | `energy_Joule`：2T 开启时返回 `UDM22(Q_eh)`，否则返回 `UDM20(q_J)` | `main_udf_2t.c:1015-1035` |
| 电导率切换 | ADJUST 里 `sigma_T = Te` 再查表（LTE 时用 `temp`） | `main_udf_2t.c:297-328` |
| 真 PDE 模式的 UDS source/diffusivity | `source_electron_energy` / `source_eh_heavy` / `diff_electron_k`（第一版未挂上） | `nonlte_2t_sources.c` |

**关键代码（Te 推进，`nonlte_2t_core.c`）**：

```c
a = nl_omega * (H + Dsum) / nl_C_num;
Te_new = (Te + nl_omega * (q_J + Dsrc + H * Th) / nl_C_num) / (1.0 + a);
if (!(Te_new > nl_te_min) || Te_new > nl_te_max || Te_new != Te_new)
    Te_new = Th;
C_UDMI(c, t, 21) = Te_new;
C_UDMI(c, t, 22) = H * (Te_new - Th);   /* Qeh 用新 Te 更新，供 energy_Joule 读取 */
```

**UDM 分配（第一版，注意原 case 只有 23 个 UDM，索引 0–22）**：

| UDM | 含义 |
|---|---|
| 0 | σ（`air_electrical_conductivity_0_1atm` 查表输出） |
| 7 | q_J 真值（`0.5ω²σ|A|²`） |
| 20 | q_J 限幅值（实际进电子推进） |
| 21 | Te [K] |
| 22 | Q_eh [W/m³] |

**配置开关 `v0/10_NonLTE_Study/04_UDF_Source/nonlte_config.txt`**（热加载，UDF 里 `fopen` 读取）：

```
TWO_T_ENABLE 1      # 0=完全退回 LTE
NE_MODE 0           # 0=Saha(Te), 1=由 sigma 反推
E_ION_EV 14.0
SIGMA_EN 1.0e-19
G_RATIO 2.0
K_E_FACTOR 1.0
Q_LOSS_FRAC 0.0
EXCHANGE_SCALE 1.0
TE_MIN 300.0 / TE_MAX 30000.0
P_GAS 10132.5
DIFFUSION_ENABLE 1
```

### 1.4 第一版跑出来的数据（TC08，`06_Test_Cases/TC08_2T_diff_v2/`）

修完 E11 单位 bug 后，`DIFFUSION_ENABLE=1` 跑 80 步：

- `Te_max = 10588 K`，`Th_max = 9842 K`，全场平均 `Te−Th ≈ 158 K`（核心趋近 LTE、边缘非平衡）；
- 对比修复前：`Te_max ≈ 2.9e4 K`、`dT_max ≈ 2e4 K`（K→eV 倒置导致，详见 §4）；
- 能量审计（`10_Validation/ENERGY_AUDIT_2T_TC08.md`，注意是 80 步未闭环短程）：

| 量 | 积分 [W] |
|---|---:|
| ∫W·qJ (UDM7) | 207740.81 |
| ∫W·qJ_limited (UDM20) | 182142.79 |
| ∫W·Qeh (UDM22) | 171926.92 |
| ∫W·(qJ−Qeh) 电子净源 | 35813.89 |

  逐点残差 `max|S_e+S_h−qJ| = 2.33e-10`；Qeh 占 qJ 的 82.8%；Fluent 原生 report definition 交叉核对偏差 0.24%/0.28%。
- 相关文件：`08_Data/test_2t_timeseries*.json`、`09_Figures/*.png`（`B_LTE_vs_NonLTE_fields.png`、`F_coupled_2T_vs_LTE.png` 等）、`12_Report/ICP_LTE_to_NonLTE_Model_Development_Report.docx`、`13_Final_Delivery/ICP_NonLTE_Model_Development.pptx`。

### 1.5 第一版期间 UDS2 真 PDE 的尝试（TC11–TC22）——没打通

- `nonlte_2t_sources.c` 定义了 `source_electron_energy`（UDS2 源，`S=(qJ−Qeh−Qloss)/cp_ref`，`dS=-H/cp_ref`）、`source_eh_heavy`、`diff_electron_k`、`init_electron_temp`。
- 结论链（`11_Logs/ERROR_LOG.md` E12–E20）：UDS2 挂载本身可行（TC10 常数源 20 步、TC19 关 2T 正常），但 `TWO_T_ENABLE=1` + 真 source 组合**第一次迭代即 SIGSEGV**；TC20（改读 UDM21 镜像）、TC21（Qeh 返回 0）单变量证伪了两个最显眼候选，唯一根因未定，按止损纪律停止。
- 后续 Gate A 的 X13 实验证明：历史上用 TUI/journal 分配 UDS 时 `uds/variables` 的 zone 关联被写成 `(zone-type . 0)(solution-zones 23)`（只挂一个 zone），导致 solver 内核结构不匹配、iterate SIGSEGV —— 与 E02 同源。修复模板见 §2.6。

---

## 2. 第二版：M1 重建（`UDS2` 真 PDE，`15_2T_Autonomous_Development`）

### 2.1 方程（`02_Model/Governing_Equations.md`）

电子能量方程（求解变量选 **单位质量电子焓**）：

```
∂(ρφ)/∂t + ∇·(ρ u φ) = ∇·(Γ ∇φ) + S_φ
φ = (5/2)·n_e·k_B·Te / ρ           [J/kg]
```

| 项 | 实现 | 公式 / 返回值 |
|---|---|---|
| 瞬态 | `DEFINE_UDS_UNSTEADY(uds_unsteady_te)` | `u_e=(3/2)n_e k_B Te = 0.6ρφ` → `*apu = -0.6ρV`，`*su = +0.6ρVφ_old` |
| 对流 | Fluent 默认质量通量 `ρu` | `ρuφ = (5/2)n_e k_B Te·u`（通量场无散，符合 UDS_FLUX 官方要求） |
| 扩散 | `DEFINE_DIFFUSIVITY(diff_te_m1)` | `Γ = k_e·2ρ/(5 n_e k_B)` [kg/(m·s)]（**实际没挂上**，见 §2.6） |
| 源项 | `DEFINE_SOURCE(src_electron_m1)` | `Q_eh = Kφ − H·Th`（对 φ 严格线性），`K = Hρ/(2.5 n_e k_B)`；`S = q_J − Kφ + H·Th`；`dS/dφ = −K` |
| 重粒子 | `DEFINE_SOURCE(energy_Joule)` | 返回 `+Q_eh = Kφ − H·Th`，`dS/dT = −H`；**原始 q_J 不再直接进重粒子**，S_inel 也不加到重粒子 |
| 初值 | `DEFINE_INIT(init_te_m1)` | 先 `UDM21=Th`，`m1_update_state` 算 ne，再 `UDS2 = 2.5 ne k_B Th/ρ` |

关键代码（`03_Implementation/UDF/nonlte_m1_uds.c`）：

```c
/* 源项：对 phi 严格线性化（Gate E 定案修复） */
phi = C_UDSI(c, t, 2);
K = H * rho / (2.5 * ne * M1_KB);
dS[eqn] = -K;
return qJ - K * phi + H * Th;
```

```c
/* 瞬态（伪瞬态） */
ce = 0.6 * rho;
*apu = -ce * V;
*su  =  ce * V * phi_old;
```

### 2.2 闭合模型（`03_Implementation/UDF/nonlte_m1_core.c`）

| 闭合量 | 公式 | 备注 |
|---|---|---|
| `n_e` | 修正 Saha：`n_e = (-S+sqrt(S²+4S·n_h))/2`，`n_h = p/(k_B Th)`；电离势降低 `Δχ` 做 3 次定点迭代（`λ_D` 含 `1+Te/Th`） | **修正旧 bug：中性数密度用 Th，不用 Te**；`χ=14 eV`、`g=2` |
| `ν_ei` | NRL：`2.91e-6·ne[cm⁻³]·lnΛ/Te[eV]^1.5` | `M1_K_TO_EV = k_B/e` |
| `ν_en` | `n_n·σ_eff·v_th`，`σ_eff = Σ x_s Q_s / Σx_s`，`x=0.74/0.20/0.03/0.03` | O₂ 截面 5.0326598e-20（MDPI 2023）；N₂/N/O = 1e-19 为工程假设 |
| `H` | `3(m_e/m_h)·n_e·k_B·(ν_ei+ν_en)·EXCHANGE_SCALE` | `m_h=14.5 amu` |
| `Q_eh` | `H(Te−Th)` | 电子失、重粒子得 |
| `k_e` | `2.5 n_e k_B (k_B Te/m_e)/(ν_ei+ν_en)` | 限幅 [1e-4, 1e6] |
| `σ` | Frost/LRK：`σ_en = n_e e²/(m_e ν_en)`，`σ_ei = n_e e²/(m_e ν_ei)`，`1/σ = 1/σ_en + 1/σ_ei`；再乘标定比 `s_ref(Th)/σ_m1(Th,Th)` 保证 Te=Th 精确回 E19 表；然后一阶惯性滤波并钳制到 `[0.5, 2]×s_ref(Th)`，下限 `SIGMA_FLOOR=1` | `SIGMA_MODE=0` 时直接用 E19 查表（Th<4550 K→1 S/m） |
| `S_inel` | N/O 电子碰撞电离损失（Gupta 速率），`INEL_ENABLE=0` 时恒 0 | 视为电子系统外部汇，不进重粒子源 |

**UDM 分配（M1，case 扩到 30 个 UDM，索引 0–29）**：

| UDM | 含义 |
|---|---|
| 21 | Te 镜像 [K] |
| 22 | Q_eh [W/m³]（诊断/滤波值，不再作为瞬时源） |
| 23 | n_e [m⁻³] |
| 24 | σ [S/m] |
| 25 | H [W/(m³·K)] |
| 26 | S_inel |
| 27 | k_e [W/(m·K)] |
| 28 | lnΛ |
| 29 | guard 保护标志 |

**UDS/UDM 分配**：UDS 2→3（UDS0/1 为磁矢势），UDM 23→30。

**配置 `03_Implementation/UDF/nonlte_m1_config.txt`**（f11 实际用的在 `04_Gate_Tests/Gate_A/case_m1/run_gateE/nonlte_m1_config.txt`，差异：f11 里 `EXCHANGE_SCALE=10.0`、`QEH_SMOOTH=0.3`、`SIGMA_SMOOTH=0.3`、`NE_SMOOTH=0.2`、`SIGMA_MODE=1`、`QJ_SCALE=1.0`）：

```
TWO_T_ENABLE 1      INEL_ENABLE 0      E_ION_EV 14.0     G_RATIO 2.0
P_GAS 10132.5       TE_MIN 300.0       TE_MAX 15000.0   SIGMA_FLOOR 1.0
EXCHANGE_SCALE 1.0  Q_SOURCE_MODE 1    # 1=UDM7 raw qJ, 0=UDM20 限幅源
X_N2 0.74 / X_O2 0.20 / X_N 0.03 / X_O 0.03
Q_O2 5.0326598e-20 / Q_N2 1e-19 / Q_N 1e-19 / Q_O 1e-19
```

### 2.3 实现文件清单（`15_2T_Autonomous_Development/03_Implementation/UDF/`）

| 文件 | 作用 |
|---|---|
| `nonlte_m1_core.c` | `m1_get_te`、修正 Saha、ν_ei/ν_en、H/k_e/σ/S_inel、`m1_update_state`（写 UDM21–29 并返回 σ 给 UDM0） |
| `nonlte_m1_uds.c` | `DEFINE_UDS_UNSTEADY(uds_unsteady_te)`、`DEFINE_DIFFUSIVITY(diff_te_m1)`、`DEFINE_SOURCE(src_electron_m1)`、`DEFINE_INIT(init_te_m1)` |
| `main_udf_m1.c` | E19 控制/电磁 UDF + M1 挂钩（`energy_Joule` 返回 Qeh；`my_adjust` 调 `m1_update_state`；`safe_udsg` 保护） |
| `air_property_m1.c` | E19 空气物性表（未改） |
| `nonlte_m1_config.txt` | 热配置 |
| `build_m1_udf.py` | 构建脚本 |

Gate A 时编译产物：`libudf/win64/2ddp_host/libudf.dll ≈ 203 KB`、`2ddp_node/libudf.dll ≈ 249 KB`，19 个 UDF 函数全部注册。

### 2.4 验证进展与结果（截至 v0 结束）

| 阶段 | 位置 | 结果 |
|---|---|---|
| Gate A 编译/加载/20 步 | `04_Gate_Tests/Gate_A/GATE_A_REPORT.md` | ✅ 通过：UDS2 真实求解（残差 2.84e3→1.37e-4），UDM21–29 活跃，0 NaN；**但 `diff_te_m1` 挂不上 → Γ 恒为 1**；20 步内 Te 从 0 起步引发启动发散（归 Gate E） |
| Gate B 独立 PDE | `Gate_B/GATE_B_REPORT.md` | ✅ 通过：关闭 ADJUST、仅 UDS2，源项线性平衡解析解精确命中：`Te = Th + S0/H = 300+1e6/1e5 = 310.00 K`；无伪推进 |
| Gate C Qeh 守恒 | `Gate_C/GATE_C_REPORT.md` | ◐ 机制通过（两侧共用同一 Qeh 反号、钳制链完整），φ 方程振荡、收敛策略未闭合 |
| Gate D/E | `Gate_D/`、`Gate_E/` | 设计未执行；实际以 `run_gateE` f0–f11 长跑代替（见下） |
| f8（900 步锁定） | `06_Results/f11_root_cause_audit/` | hot cells 903，Te mean/max 4002/9150 K，σ 中位 306 S/m，61% 格子贴 σ floor |
| f9 长跑 | 同上 | 30000 步二次失稳，热区 1350 cells，Te 4249/14985 K |
| f11（30 kW 闭环正式短跑） | `Gate_A/case_m1/run_gateE/` | ❌ **熄火**：Tg 8909→316 K，I 撞 2000 A，P→4.7 W；qJ 30 kW 而 Qg≈39 kW，电子池 −9 kW 赤字 |
| 根因审计 | `06_Results/f11_root_cause_audit/ICP_2T_f11_ROOT_CAUSE_AUDIT.md` | 铁证 #1：`ne floor=1` → `Te_phi=φρ/(2.5 ne k_B)` 冷区中位 2.9e21 K，**63.8% 格子 Te_phi>15000 K**，Qeh 被冷区伪影抬高；#3 非 LTE 钳制 `[0.5,2]×s_ref` 截断响应；#4 `diff_te_m1` 从未生效 |
| D0-fix 方案 C（Qeh 源统一用钳制 Te） | `16_D0fix_Validation/` | 静态 5/5 PASS；D1（关控制律仍）Tg 掉 2377 K → 失败 |
| D0-fix 方案 v2（clamp 端点） | `17_D0fix_v2_ClampToLimits/` | 更差：Tg 掉 3064 K、Qeh 归零 → 失败 |
| D0-fix 方案 v3（LTE 退化混合） | 仅静态验证 | `w` 中位数=1 触发不了 → 未实施 |
| **最终诊断** | 同上附录 B/C | **UDS2=φ 把 n_e 捆绑进变量**：`Te_phi=φρ/(2.5 ne k_B)` 在 n_e 跨 20 个数量级时病态；`m1_get_te` 大面积回退 Th → Qeh≈0 → 重粒子只收 Qeh 不收 qJ → 气体必然冷却。建议重构：UDS2 直接存 Te（或与 ne 解耦的焓变量）+ `energy_Joule` 在 Te≈Th 时平滑退化回 qJ |

**2T 能量账本复核**（`06_Results/2T_energy_audit/2T_Energy_Audit_Report.md`）：

- 含电离汇后闭箱 0D 能量账本闭合（残差 6e-5 / 2.8e-2）；
- 有效电子热容在 6500 K 时电离部分 `χ·∂ne/∂Te ≈ 0.85 J/(m³·K)` 占 99.8%；`τ_Te≈0.2 ms`、`τ_Th≈12 ms`（Te 快变量、Th 慢变量）；
- 稳态扫描：`Th=6000 K, qJ=3e7` 唯一根 `Te_ss=6839 K`（Qeh/qJ=1）；高温 9040 K 时 ΔT 仅数 K，自动退化 LTE。

### 2.5 关键经验（M1 阶段新增，给参考者）

1. **UDS2 分配后必须修 `rp` 变量**：journal 分配 UDS 后 `uds/variables` 的 zone 关联会变成单 zone 23，导致 iterate SIGSEGV（X13 根因）。修复模板：
   ```python
   ENTRY = '((domain-id . 1) (zone-type . 2) (solution-zones 24 22 23) (flux-fcn . "none") (unsteady-fcn . "default"))'
   s.scheme_eval.eval("(rpsetvar 'uds/variables '(" + ENTRY + " " + ENTRY + " " + ENTRY + "))")
   s.scheme_eval.eval("(rpsetvar 'uds/scheme '(1 1 1))")
   # 然后必须 write_case + read_case 往返才生效
   ```
2. **Fluent 2024 R2 settings API 挂不上 UDS 扩散率 UDF**：`uds/diffusivities` 无对应 rp-var，`materials/fluid/.../uds_diffusivities/uds-2/user_defined_function` 恒 inactive → `diff_te_m1` 编译加载但**从未被调用**，实际 Γ=1 常数。
3. **DEFINE_UDS_UNSTEADY 要守卫**：伪瞬态下首迭代 `SV_UDSI_M1(2)` 未分配，直接 `C_STORAGE_R` 会 SIGSEGV；需 `SV_ALLOCATED_P(t, svm)` 检查。
4. **source 严格对 φ 线性化**：`Qeh=Kφ−H·Th`，`dS=−K`；不要用 ADJUST 里滤波滞后的 UDM22 当源（曾导致 φ 负值）。
5. **两端口径必须同一瞬时式**：重粒子 `energy_Joule` 与电子源用同一个 `Kφ−H·Th`，逐格守恒；UDM22 只作诊断。
6. **Saha 对 Te 指数敏感**：Te 每 +100 K 电离度约 +25%，显式耦合下 σ→qJ→Te 正反馈增益过高；f 系列用过 `NE_SMOOTH/SIGMA_SMOOTH/QEH_SMOOTH ` 一阶惯性滤波当数值稳定器（稳态不影响解，但属于工程脚手架）。

---

## 3. 两代实现对照速查

| 维度 | 第一版（`10_NonLTE_Study`） | 第二版 M1（`15_2T_Autonomous_Development`） |
|---|---|---|
| Te 载体 | `UDM21`（ADJUST 伪时间） | `UDS2 = φ=(5/2)ne kB Te/ρ`（Fluent 原生 PDE） |
| 方程 | `∇·(k_e∇Te)+qJ−H(Te−Th)=0`（手写扩散，无对流） | 完整 UDS：瞬态 + 对流 + 扩散 + 源 |
| 扩散 | 手写面邻居半隐式（Dsum 进分母） | `DEFINE_DIFFUSIVITY` 写好了但没挂上，Γ=1 |
| σ | `σ_table(Te)`（LTE 表换自变量） | Frost/LRK(Te,Th,ne) × LTE 标定比，钳制 `[0.5,2]×s_ref` |
| ne | Saha(Te)，中性密度用 Te（旧 bug） | 修正 Saha(Te)，中性密度用 Th，含 Δχ 电离势降低 |
| 重粒子源 | `energy_Joule` 返回 UDM22(Qeh) | `energy_Joule` 返回 `Kφ−H·Th`，dS=−H |
| UDM | 0–22（21 Te, 22 Qeh, 7/20 qJ） | 0–29（21 Te, 22 Qeh, 23 ne, 24 σ, 25 H, 26 Sinel, 27 ke, 28 lnΛ, 29 guard） |
| 配置 | `nonlte_config.txt` | `nonlte_m1_config.txt` |
| 最终状态 | TC08 80 步稳态近似可跑；UDS 真 PDE 未打通 | Gate A/B/C 通过；30 kW 闭环熄火；UDS2 变量重构未做 |

---

## 4. 踩坑与纠错台账（按参考价值排序）

完整记录：`v0/10_NonLTE_Study/11_Logs/ERROR_LOG.md`（E01–E21）、`v0/15_2T_Autonomous_Development/01_Audit/REPORT_Historical_Failure_Analysis.md`、`07_Reports/REPORT_Failure_and_Correction.md`（F-01–F-09）。

| 坑 | 现象 | 根因 / 修复 |
|---|---|---|
| **K→eV 单位倒置（E11）** | Te 冲顶 2.9e4 K、Qeh 1e9 W/m³ | `Te_eV = Te*e/kB` 写反（应 `Te*kB/e`），ν_ei 被压制 ~1e11 倍、H 偏小 30–190 倍。修复后 Te_max 1.06e4 K。**1 eV = 11604.5 K 务必自检** |
| **UDM 越界（E01）** | 首迭代 SIGSEGV | 原 case 只有 23 个 UDM（0–22），代码用了 21–26；重新分配 UDM21/22，其余现算 |
| **显式推进失稳（E07）** | Te 冲上限 | 显式稳定条件 `ωH/C<1` 被破坏；改半隐式（交换项进分母）；扩散显式数≈50 也须把 Dsum 放进分母 |
| **UDS 分配 zone 关联（X13）** | iterate SIGSEGV、收敛判定错乱 | journal 分配 UDS 后 `uds/variables` 被写成单 zone 23；用 §2.5 的 `rpsetvar` + write/read 往返修复 |
| **编译假成功（E10/E15）** | 打印 COMPILE_LOAD_OK 但函数未加载 | TUI `compiled-functions compile` 返回成功≠scons 编译成功；必须检查 `2ddp_host/node` 两个 DLL 大小、从 `.trn` 提取真实 C 错误 |
| **路径转义（E16）** | `\nonlte_2t_core.c` 找不到 | Windows 绝对路径中的 `\n` 被 TUI 当换行；一律复制 .c 到 Fluent cwd 后用相对文件名 |
| **配置缺失第三态（E17）** | 崩溃不可归因 | 未复制 `nonlte_config.txt`/`control_config.txt`，UDF 用默认值组合运行在既非 LTE 也非 UDS 的混合态；每个 case 必须显式复制配置 |
| **UDS2 挂载误判（E02→E12）** | 判为"schema 缓存不可绕过" | 真实原因是写 source 时写成 `cur["uds-2"]` 而非 `cur["terms"]["uds-2"]`，且探测 UDF 函数未定义；结论已作废 |
| **僵尸 Fluent 会话（E05）** | 后续会话一迭代就崩 | 3ddp 会话异常未 `exit()` 占用端口/授权；脚本必须 try/finally `s.exit()` |
| **UDS2 值存储在初始化阶段野指针（E13/E14）** | SIGSEGV | ADJUST/初始化阶段 `C_UDSI` 可能未分配；需 `SV_ALLOCATED_P(t, SV_UDS_I(2))` 检查并回落 |
| **`DEFINE_UDS_UNSTEADY` 首迭代（Gate A X14）** | SIGSEGV 栈 `solver_update` | `C_STORAGE_R` 无守卫；加 `SV_ALLOCATED_P(t, SV_UDSI_M1(2))` |
| **φ 变量结构缺陷（最终）** | 30 kW 闭环 f11 熄火；Tg 持续下降 | `φ∝ne·Te`，冷区 ne 低至 1 使 `Te=φρ/(2.5 ne kB)` 反算 63.8% 格子 >15000 K；回退 Th → Qeh=0 → 重粒子失热。**根因在变量选择，三种 Qeh 钳制方案全失败** |
| **HE 能量通量无散（F-04）** | — | 若自定义 `DEFINE_UDS_FLUX=2.5 ne kB u A`，ne 空间变化会导致通量不守恒；改用默认质量通量 `ρuφ` |
| **瞬态系数量纲（F-06）** | — | `u_e=(3/5)ρφ`，`*apu=-0.6ρV`，`*su=+0.6ρVφ_old`（不是 1.5 ne kB） |
| **Sinel 误加重粒子（F-08）** | — | Sinel 是电子系统外部汇，只从电子方程扣，不加重粒子 |
| **qJ 口径（F-09）** | — | 电子源默认取 UDM7 raw（权威），UDM20 只是数值限幅源 |

---

## 5. 文件索引（按"想给别人讲清楚"的阅读顺序）

| 想了解什么 | 打开 |
|---|---|
| 2T 预研总入口 | `v0/README.md` 目录对照表（10_NonLTE_Study / 15_2T_Autonomous_Development 两行） |
| 第一版设计思路与公式 | `v0/10_NonLTE_Study/03_Minimal_2T_Model/model_design_v1.md` |
| 第一版源码 | `v0/10_NonLTE_Study/04_UDF_Source/{nonlte_2t_core.c, nonlte_2t_sources.c, main_udf_2t.c, nonlte_config.txt}` |
| 第一版纠错全记录 | `v0/10_NonLTE_Study/11_Logs/ERROR_LOG.md` |
| 第一版物理审计（A1–A5） | `v0/10_NonLTE_Study/14_Physics_Audit/A_TWO_T_PHYSICS_AUDIT.md` |
| 第一版 TC08 算例与结果 | `v0/10_NonLTE_Study/06_Test_Cases/TC08_2T_diff_v2/`（含 `README_打开说明.md`、`MANIFEST.md5`、`data_2t_result.dat.h5`） |
| 第一版能量审计 | `v0/10_NonLTE_Study/10_Validation/ENERGY_AUDIT_2T_TC08.md` |
| 第一版图文报告 / PPT | `v0/10_NonLTE_Study/12_Report/ICP_LTE_to_NonLTE_Model_Development_Report.docx`、`13_Final_Delivery/ICP_NonLTE_Model_Development.pptx`、`22_Final_Report/` |
| M1 方程与闭合公式 | `v0/15_2T_Autonomous_Development/02_Model/Governing_Equations.md`、`REPORT_2T_Physical_Model.md`、`M1_Equation_Audit.xlsx` |
| M1 历史失败复盘 | `v0/15_2T_Autonomous_Development/01_Audit/REPORT_Historical_Failure_Analysis.md`、`07_Reports/REPORT_Failure_and_Correction.md` |
| M1 源码 | `v0/15_2T_Autonomous_Development/03_Implementation/UDF/{nonlte_m1_core.c, nonlte_m1_uds.c, main_udf_m1.c, air_property_m1.c, nonlte_m1_config.txt}` |
| M1 Gate A/B/C 报告 | `04_Gate_Tests/Gate_A/GATE_A_REPORT.md`、`Gate_B/GATE_B_REPORT.md`、`Gate_C/GATE_C_REPORT.md` |
| M1 长跑与根因审计（最重要） | `06_Results/f11_root_cause_audit/ICP_2T_f11_ROOT_CAUSE_AUDIT.md`（含 f8/f9/f11 时序、D0/D1、D0fix 方案 C/v2/v3 全过程） |
| M1 能量账本复核 | `06_Results/2T_energy_audit/2T_Energy_Audit_Report.md`、`2T_equation_reconstruction/2T_Control_Equation_Reconstruction_Report.md` |
| D0fix 两方案源码/补丁 | `16_D0fix_Validation/`、`17_D0fix_v2_ClampToLimits/`（各含 00_Backup、01_UDF_Modified、02_Reports/*.patch） |
| 2T 状态一句话 | `docs/VERSION_HISTORY.md` 附录 B |

---

## 6. 给参考者的提醒

1. **直接复用第一版（`nonlte_2t_core.c`）是成本最低的"跑通"路径**：它不改 case 的 UDS 数量、不依赖 Fluent UDS 挂载，只需 23 个 UDM 以内 + 两份配置即可在 E19 case 上跑；但只能当"最小 2T 稳态近似"，不能宣称求解了电子能量 PDE（无对流、不进残差）。
2. **要真 PDE，必须从 M1 的教训出发**：UDS2 不要存 `φ=(5/2)ne kB Te/ρ`（ne 捆绑导致冷区反算病态），改为直接存 Te [K] 或与 ne 解耦的焓变量；同时 `energy_Joule` 在 Te≈Th 时要平滑退化回 qJ，否则 LTE 极限下重粒子收不到热。
3. **落地前的硬检查**：DLL 大小（host/node 双 DLL）+ transcript 函数列表；`uds/variables` 的 `solution-zones 24 22 23`；每个 case 目录复制两份 config；`Te_eV = Te*kB/e` 单位自检；`DEFINE_UDS_UNSTEADY` 加 `SV_ALLOCATED_P` 守卫。
4. **数字口径**：TC08 的 208 kW 是 80 步未闭环短程，不是 30 kW；f11 是 30 kW 闭环但已熄火，不能当稳态结果引用。任何对外汇报以 E19 单温 LTE 为基线，2T 只写"预研/未完成"。