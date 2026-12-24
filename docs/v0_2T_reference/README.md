# v0 双温度（2T）模型 · 代码与数据参考包

从 `v0/` 只读复制出来的源码、配置、报告和关键数据，供他人直接阅读/取用。**原 `v0/` 未做任何修改。**

- 总说明（原理、公式、两代对照、踩坑、文件索引）：`00_V0_2T_MODEL_REFERENCE_总说明.md`
- 原始出处：第一版 `v0/10_NonLTE_Study/`；第二版 `v0/15_2T_Autonomous_Development/`

---

## 目录结构

### `01_第一版_UDM伪时间/`（2026-11-23~24，Te 存 UDM21，ADJUST 伪时间推进）

| 文件 | 说明 |
|---|---|
| `nonlte_2t_core.c` | **2T 核心**：Saha ne、ν_ei/ν_en、H、k_e、面邻居扩散、`nl_advance_te_field()` 半隐式推进 Te |
| `nonlte_2t_sources.c` | UDS2 真 PDE 版宏（`source_electron_energy` / `source_eh_heavy` / `diff_electron_k` / `init_electron_temp`，第一版未挂上） |
| `main_udf_2t.c` | E19 主 UDF + 2T 改造（`my_adjust` 里 σ 用 Te 查表；`energy_Joule` 2T 时返回 `UDM22=Q_eh`） |
| `air_property_2t.c` | 空气物性（σ 表） |
| `nonlte_config.txt` | 第一版热配置（`TWO_T_ENABLE`/`DIFFUSION_ENABLE`/`TE_MIN/MAX` 等） |
| `model_design_v1.md` | 第一版设计文档（变量、方程、Q_eh、验证判据） |
| `A_TWO_T_PHYSICS_AUDIT.md` | 第一版物理审计（判决：UDM 伪时间稳态近似，非完整 PDE） |
| `ENERGY_AUDIT_2T_TC08.md` | TC08 能量审计（qJ/Qeh/净源积分、82.8%） |
| `ERROR_LOG.md` | E01–E21 纠错全记录（K→eV bug、UDM 越界、UDS 挂载、编译路径等） |
| `test_2t_timeseries_diff0.json` / `diff1.json` / `test_2t_timeseries.json` | TC 系列 Te 时序（无扩散 / 有扩散 / 早期） |
| `energy_audit_2t.py` / `compute_power_tc08.py` | 能量审计与功率积分脚本 |
| `TC08_README_打开说明.md` / `TC08_MANIFEST.md5` | TC08 算例说明与文件校验 |

### `02_第二版_M1_UDS2真PDE/`（2026-11-27~12-02，UDS2 存 φ=(5/2)ne kB Te/ρ）

| 文件 | 说明 |
|---|---|
| `nonlte_m1_core.c` | **M1 核心**：修正 Saha、ν/H/k_e/σ(Frost)/S_inel、`m1_update_state()` 写 UDM21–29 |
| `nonlte_m1_uds.c` | **UDS2 方程宏**：`uds_unsteady_te`（0.6ρ）、`diff_te_m1`、`src_electron_m1`（对 φ 严格线性）、`init_te_m1` |
| `main_udf_m1.c` | E19 主 UDF + M1（`energy_Joule` 返回 `Kφ−H·Th`，`dS=−H`） |
| `air_property_m1.c` | 空气物性（σ 表） |
| `nonlte_m1_config.txt` | 默认配置（EXCHANGE_SCALE=1） |
| `nonlte_m1_config_f11实际配置.txt` | f11 长跑实际配置（EXCHANGE_SCALE=10、SMOOTH=0.3/0.3/0.2、SIGMA_MODE=1） |
| `Governing_Equations.md` | M1 控制方程与闭合（完整推导） |
| `GATE_A_REPORT.md` / `GATE_B_REPORT.md` | Gate A（编译/加载/UDS2 真解 20 步）、Gate B（解析解 310.00 K 精确命中） |
| `ICP_2T_f11_ROOT_CAUSE_AUDIT.md` | **最重要**：f8/f9/f11 长跑、根因审计、D0/D1、D0fix 方案 C/v2/v3 全过程 |
| `2T_Energy_Audit_Report.md` | 2T 能量账本复核（电离热容、Te/Th 时间尺度分离、稳态扫描） |
| `data/f11_timeseries.csv` | f11 时序（10000 行：Tg/σ/I/P 等） |
| `data/energy_budget_f11.csv` | f11 能量收支 |
| `data/D0_verdict.csv` / `D1_verdict.csv` / `D0fix_verify_result.csv` | D0 判定、D1 验证、D0fix 静态验证 |
| `data/e19_sigma_table.csv` | E19 电导率表全表（298 行） |

---

## 关键代码入口（先看这三处）

1. 第一版 Te 推进（`01_.../nonlte_2t_core.c`）：
   ```c
   a = nl_omega * (H + Dsum) / nl_C_num;
   Te_new = (Te + nl_omega * (q_J + Dsrc + H * Th) / nl_C_num) / (1.0 + a);
   C_UDMI(c, t, 21) = Te_new;
   C_UDMI(c, t, 22) = H * (Te_new - Th);
   ```
2. 第二版 UDS2 源项（`02_.../nonlte_m1_uds.c`）：
   ```c
   phi = C_UDSI(c, t, 2);
   K = H * rho / (2.5 * ne * M1_KB);
   dS[eqn] = -K;
   return qJ - K * phi + H * Th;
   ```
3. 两版共用的总开关（`main_udf_*.c` 的 `energy_Joule`）：2T 模式下重粒子只收 `Q_eh`，不再收 `q_J`。

## 使用注意

- 两份 `.c` 均为 **UTF-8 with BOM**（中文注释；MSVC 无 BOM 会报 C4819/C2001），复制/编辑时不要去掉 BOM。
- Fluent 为 2ddp；第一版只需 23 个 UDM，第二版需 UDS=3、UDM=30，且要按 `00_...总说明.md` §2.5 的 `rpsetvar` 模板修复 `uds/variables` 后再 write/read 往返。
- 口头/对外口径：v0 的 2T 是预研，**未获得可信 30 kW 稳态**；第一版是 UDM 稳态近似，第二版 UDS2 真 PDE 框架通过 Gate A/B 但 f11 闭环熄火，根因是 φ 变量捆绑 n_e 的结构性缺陷，重构未做。