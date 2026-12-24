# ICP v1.6　全过程稳态（Fluent Steady）实时电磁耦合

**当前推荐包（可直接运行）**：[`01_LATEST_STABLE/`](01_LATEST_STABLE/README.md) —— 稳态自持末场 Case/Data + UDF v1.7 两份源码 + restart 配方，`.\RUN_RESTART.ps1 -RunId <ID>` 一键新进程续算（默认 5000 步，约 15 分钟）。
**纯稳态冷起包**：[`02_COLD_START_STEADY/`](02_COLD_START_STEADY/README.md) —— 冷 case + UDF v1.7 + 纯稳态配方，`.\RUN_COLD_STEADY.ps1 -RunId <ID>` 从 300 K 标准初始化 17 440 步单进程跑到同一稳态（约 35–45 分钟）。
**状态页**：[`STATUS.md`](STATUS.md)　｜　**本轮报告**：[`03_MAIN_REPORT/SteadyFollowup/REPORT.md`](03_MAIN_REPORT/SteadyFollowup/REPORT.md)（[HTML](03_MAIN_REPORT/SteadyFollowup/REPORT.html) · [PDF](03_MAIN_REPORT/SteadyFollowup/REPORT.pdf)）

**结论一句话**：按 `00_TASKBOOK/NEXT_STEADY.md` 只用 Fluent Steady，把温度松弛恢复为 0.2（上轮误为 0.5）后，热续算链 H12_T02→L→L2→L3（累计 14 500 步）与纯稳态冷起链 CS_Cold03→04→05（300 K 标准初始化起，17 440 步）**都收敛到同一 27 kW 实时 RF 自持稳态并全部过验收**：末三个 1000 窗＋合并窗最差 ≤0.274 %、原生热差 ≤7.3 W、质量差 ≤3.4e-8 kg/s、P7 = P20 = 27 000 W、零辅助、零冻结；5000 K 热柱连通 813.33 mm（达 662/811，孤立 0）；662 mm 五点 RMSE 90.2 K、5/5 落棒；两包各自复制到新路径、新进程实测通过。

## 第一屏四问答

| 我要做什么 | 答案 |
|---|---|
| 现在要运行 | 续算用 `01_LATEST_STABLE\RUN_RESTART.ps1 -RunId <ID> [-Iters 5000]`；从零复核冷起用 `02_COLD_START_STEADY\RUN_COLD_STEADY.ps1 -RunId <ID>`（均为单进程 Fluent 2024 R2 `v242_plain`） |
| 稳态是怎么拿到的 | 同一父场 `R3LiveCoupled/final` 只变温度松弛 0.5→0.2（ω 0.2、rf_every 8、CFL 2、URF 0.2、live 27 kW、aux 0）：慢振荡单调衰减，14 500 步过全部窗口；对照 ω=1（H10_T02，温度松弛同为 0.2）是等幅极限环，证明两者都必要。详见 `03_MAIN_REPORT/SteadyFollowup/REPORT.md` §3–§4 |
| 是完整电磁吗 | 是：每 8 迭代以实时 σ(T) 重算 A 场 → K·I² → q、Fx、Fr 全施加（倍率 1）；P_rf = P7 = P20 = 27 000 W，P_aux = 0，I = 407.36 A < 650 A，零冻结、零限流 |
| 纯稳态冷起能复现吗 | 能：300 K 标准初始化 → 零源冷流 80 步 → 18 kW shape 1 宽源预热至 160 步 → RF 份额分档 live 接管（27 kW 包络）→ S3f 3500 步 → rf_only 13 500 步，共 17 440 步；末场与热续算末场一致（四站 ≤0.7 K、662 五点 RMSE 90.19 K） |

## 目录

- `00_TASKBOOK/` 任务书（旧任务书 + 本轮的 `NEXT_STEADY.md`）
- `00_REVIEW/` 旧轮问题复盘（历史，保留）
- `01_LATEST_STABLE/` **稳态续算包（已交付）**：末场 Case/Data（`ICP16_Air_10kPa_1p8gps_27kW_LiveRF_Stable.*`）、`main_udf.c`（v1.7 schema 17）、`air_property_0_1atm.c`、`RUN_RESTART.ps1`、`runtime/`（`run_restart_pkg.py`、`run_cold16.py`、`restart_config.json`、`control_restart.txt`、`mesh_manifest.csv`）、README、MANIFEST、SHA256SUMS
- `02_COLD_START_STEADY/` **纯稳态冷起包（已交付）**：冷 case、两份源码、`RUN_COLD_STEADY.ps1`、`runtime/`（`run_cold_steady_pkg.py`、`cold_steady_recipe.json`、`run_cold16.py`、`mesh_manifest.csv`）、README、MANIFEST、SHA256SUMS
- `02_COLD_START/` **瞬态冷起包（旧轮，原样保留）**：C21-A 瞬态配方，不是稳态包
- `03_MAIN_REPORT/` 旧轮主报告（REPORT.md/html/pdf、图 M01–M18，原样保留；勘误见 SteadyFollowup/ERRATA.md）
- `03_MAIN_REPORT/SteadyFollowup/` **本轮报告（已交付）**：REPORT.md/html/pdf、ERRATA.md（原始证据复核 E1–E19）、CASE_MATRIX.csv、acceptance.json、provenance.csv、SHA256SUMS.txt、figures/F01–F10、data/、evidence/、scripts/、failures/
- `STATUS.md` 状态页
- `04_YU2019_LiveRF/` **附加任务 A 已完成**：喻明浩 2019 实时电磁 30 kW 对标，`REPORT.pdf`（14 页，A01–A24），Y19_EM28/29/30 + Y19_RE30 配对重启验证；`05_YU2014_Prescribed/` **附加任务 B 已完成**：Yu 2014 指定热源五包对标，`REPORT.pdf`（14 页，B01–B20）。两报告均为附加任务自验，不改变主线验收与 01/02 封存包。
- 原始试验：`v1/experiments/Steady16/`（本轮全部算例、分析、日志、失败现场）；`v1/experiments/Cold16/`、`Extend27/`、`V1Final/`（旧轮）

## 关键哈希（SHA256 前 12 位）

- 末场 Case `5afd451cdab3` / Data `aeb8825250c1`（= `Steady16/H12_T02L3/final.*`）
- UDF v1.7 `main_udf.c` `35e6d7c06c36`；物性表 `8676b4525a33`；冻结运行器 `run_cold16.py` `e89c5f558838`
- 冷 case `10d9b1be38a9`（= `V1Final/G0AR/step5000.cas.h5`）
- 包清单：01 `SHA256SUMS.txt` `368924ffbbf6…`（11 文件）；02 `SHA256SUMS.txt` `ff9669fb1fec…`（9 文件）

## 历史（旧轮，原样保留）

- 旧任务书：[Markdown](00_TASKBOOK/TASKBOOK.md) ｜ 旧主报告：[REPORT.md](03_MAIN_REPORT/REPORT.md) ｜ 勘误：[SteadyFollowup/ERRATA.md](03_MAIN_REPORT/SteadyFollowup/ERRATA.md)