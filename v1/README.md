# v1 总体导览：版本、算例、UDF、报告怎么找

> **一句话（2026-12-23 更新）：要运行最新 30 kW 全实时电磁全耦合稳定算例，直接进 [`1.7/01_BEST_FULL_COUPLED_30kW/`](1.7/01_BEST_FULL_COUPLED_30kW/README.md)（全截面 S00，新进程重启验证通过）；窄缝进气研究包为 [`1.7/02_BEST_SLOT_INLET/`](1.7/02_BEST_SLOT_INLET/README.md)（2.5 mm 外环，30 kW 稳态候选）；完整图文报告 [`1.7/04_REPORT/REPORT.pdf`](1.7/04_REPORT/REPORT.pdf)，2019 专项 [`1.7/05_COMPARISON_YU2019/REPORT.pdf`](1.7/05_COMPARISON_YU2019/REPORT.pdf)。** v1.6 的 27 kW 稳定包 [`1.6/01_LATEST_STABLE/`](1.6/01_LATEST_STABLE/README.md) 与冷起包 [`1.6/02_COLD_START_STEADY/`](1.6/02_COLD_START_STEADY/README.md) 保持不覆盖；v1.7 未做 S02/S03/S04 与 30 kW 冷起，详见 [1.7/STATUS.md](1.7/STATUS.md)。

## 收尾归档（2026-12-23）

普通三匝后腔单温空气模型已跑通。推荐 S00 作稳态运行基准，S01 作窄缝对照，27 kW 辅助冷起包与 G0AR 指定热源包各自保留。归档索引、独立科研图件和新版开题可从本机工作台的“代表性算例与图组”进入。五匝装置按 v2 独立验证。

## 最新交付：v1.7（窄缝进气与 30 kW 全耦合稳态）

| 我想…… | 去哪里 |
|---|---|
| 运行 30 kW 全耦合稳定包（推荐） | [`1.7/01_BEST_FULL_COUPLED_30kW/`](1.7/01_BEST_FULL_COUPLED_30kW/README.md) |
| 运行 2.5 mm 窄缝 30 kW 候选包 | [`1.7/02_BEST_SLOT_INLET/`](1.7/02_BEST_SLOT_INLET/README.md) |
| 看 v1.7 总报告（35 图） | [`1.7/04_REPORT/REPORT.pdf`](1.7/04_REPORT/REPORT.pdf) · [`REPORT.html`](1.7/04_REPORT/REPORT.html) |
| 看 2019 文献专项对标 | [`1.7/05_COMPARISON_YU2019/REPORT.pdf`](1.7/05_COMPARISON_YU2019/REPORT.pdf) |
| 看状态/矩阵/入口 | [`1.7/STATUS.md`](1.7/STATUS.md) · [`1.7/CASE_MATRIX.csv`](1.7/CASE_MATRIX.csv) · [`1.7/00_START_HERE/README.md`](1.7/00_START_HERE/README.md) |

## 上一轮回顾与 v1.6

[项目问题总复盘（9类39项）](1.6/00_REVIEW/REPORT.md) · [图文版](1.6/00_REVIEW/REPORT.html)记录问题、处理方法、证据和未解决项。[v1.6 入口](1.6/README.md)提供 29 页冷起与抗振荡任务书。v1.6 尚无已验收算例。旧 live_omega=0.2 试验存在写入缺口，需要重验。

冻结分支恢复后腔并不等于完整实时反馈与高流率冷起已完成。持续振荡属于主线验收项。主线完成后，再执行两篇论文的独立对标。

[39项问题CSV](1.6/00_REVIEW/ISSUE_REGISTER.csv)可按类别和当前状态筛选。总复盘覆盖物性、壁损、源项、控制、冷起、重启、网格、守恒、文献与交付，不限于两个表现问题。

## 快速入口

| 我想…… | 去哪里 |
|---|---|
| 运行最新稳定算例（v1.5） | [`FINAL/07_Extend27_FrozenRF_Stable_27kW/`](FINAL/07_Extend27_FrozenRF_Stable_27kW/README.md)（Case+Data+UDF+冻结源齐全） |
| 看 v1.5 报告与算例来源/区别 | [`1.5/Extend27/README.md`](1.5/Extend27/README.md) · [`REPORT.html`](1.5/Extend27/REPORT.html) · [`REPORT.md`](1.5/Extend27/REPORT.md) · [`CASE_MATRIX.csv`](1.5/Extend27/CASE_MATRIX.csv) |
| 运行 v1.4 对外基线（27 kW 指定源 Q01） | [`FINAL/01_Q01_Prescribed_Stable/`](FINAL/01_Q01_Prescribed_Stable/README.md) |
| 看 v1.4 对外报告 | [`RESULTS/V1Final/REPORT.html`](RESULTS/V1Final/REPORT.html) · [`REPORT.pdf`](RESULTS/V1Final/REPORT.pdf) · 总入口 [`START_HERE.html`](START_HERE.html) |
| 查最新状态/决策 | [`../docs/CURRENT_STATUS.md`](../docs/CURRENT_STATUS.md) · [`../docs/VERSION_HISTORY.md`](../docs/VERSION_HISTORY.md) |
| 查原始试验、未归档配对场 | [`experiments/README.md`](experiments/README.md)（原始证据；仍在本机，二进制场不入 Git） |
| 查 UDF 规范源 | [`../src/udf/README.md`](../src/udf/README.md)（目前仍为 v1.4 的 `q01_prescribed`、`c90_full_inlet`；R3 未通过，未发布新规范源） |

## 目录地图（谁是谁）

| 目录 | 是什么 | 状态/入口 |
|---|---|---|
| `1.0/` | 最早期 v1.0 工作台：旧 case、`main_udf_v1.c`、`air_property_0_1atm.c`、编译/运行日志与 `report/V1.0_REPORT.md` | 历史只读；[`1.0/README.md`](1.0/README.md) |
| `1.1/` | v1.1 工作台：case、udf、run、diag、logs、report、dist | 历史只读；[`1.1/README.md`](1.1/README.md) |
| `1.3/` | v1.3 C90 交付快照：`C90_18/` 可续算包、`output/` PDF、`C90.html`、`comparison.csv` 等 | 历史交付；[`1.3/README.md`](1.3/README.md) |
| `v1.1.1/` | 朋友 R1/R2.1/R3.1 三版与 12 个旧试验的本地归档（目录名，不是正式标签，旧通道缺后腔体） | 仅历史比较；[`v1.1.1/README.md`](v1.1.1/README.md) |
| `1.5/` | **最新内部迭代 v1.5**：`Extend27/` 验收包（报告、图、分析 JSON、关键 c90、脚本、算例矩阵） | 当前内部；[`1.5/README.md`](1.5/README.md) / [`Extend27/README.md`](1.5/Extend27/README.md) |
| `FINAL/` | **可直接运行的交付算例包**：01–06 是 v1.4 六套配对场，07 是 v1.5 冻结 RF 稳定包；每包自带 Case+Data+两份 C+收支/哈希/README | 运行入口；[`FINAL/README.md`](FINAL/README.md) |
| `RESULTS/` | 各阶段报告、图、CSV/JSON 数值证据；`V1Final/` 是 v1.4 对外报告，`V1.5_*` 见 `1.5/Extend27/` | 看结果；[`RESULTS/README.md`](RESULTS/README.md) |
| `experiments/` | 全部原始试验目录（含 C90、Chamber15、Extend27、Mesh14/16、Paper14、Study14、UDS14、V15Audit、V1Final、Yu14Match、RFPlan）；保留配对场、日志、控制文件与失败现场 | 原始证据；[`experiments/README.md`](experiments/README.md) |
| `mesh/` | 原始几何网格文件：`mesh/1/128.msh`、`128.scdoc` | 网格输入；[`mesh/README.md`](mesh/README.md) |
| `reference/` | 第三方/公开参考项目（EHD corona、Ga75In25 3D MHD、Multiphysics thermal plasma 等）；只作参考 | 只读；[`reference/README.md`](reference/README.md) |

## 版本命名对照（别把目录名当文件名猜）

| 名称 | 实际含义 | 能否直接运行 |
|---|---|---|
| v1.0 / `1.0/` | 最早 v1 工作台（早期 UDF/日志） | 历史参考，不建议 |
| v1.1 / `1.1/` | v1.1 工作台（旧模型/试验） | 历史参考，不建议 |
| v1.1.1 / `v1.1.1/` | 本地研究包归档（不是发布标签；B 组旧通道缺后腔体） | 不用于新算例 |
| v1.3.0 / `1.3/` | C90 历史交付快照 | 可续算参考，优先用 `FINAL/` |
| v1.4.0 / `FINAL/01–06` | 对外汇报基线（E19 之后迭代仅内部）；六套配对场，见下表 | 01/02 可运行初筛通过 |
| v1.5 / `1.5/Extend27` + `FINAL/07` | 内部迭代：27 kW 从指定源分步恢复 RF 电磁的 Extend27；R1/R2 通过，R3 未通过 | `FINAL/07` 可运行（冻结 RF 稳定分支） |

## FINAL/ 可运行算例总表

| 文件夹 | 版本 | 来源 | 物理模型 | 功率/流量 | 状态 |
|---|---|---|---|---:|---|
| `01_Q01_Prescribed_Stable` | v1.4 | G0AR/step5000 | 指定 Q01 热源，无 RF/力 | 27 kW / 1.8 g/s | 初筛通过；v1.4 对外基准 |
| `02_C90_FullInlet_EM_Stable` | v1.4 | C90FullR/resumed400 | 旧版全入口电磁（原物性、30 kW） | 30 kW / 1.8 g/s | 初筛通过；旧 RF 对照，物理适用性有限 |
| `03_Q01_Medium_Grid` | v1.4 | G1R/step5000 | 指定源，中网格 | 27 kW / 1.8 g/s | 网格研究 |
| `04_Q01_Fine_Grid` | v1.4 | G2R/step5000 | 指定源，细网格 | 27 kW / 1.8 g/s | 网格研究 |
| `05_Paper_90kW_2gs` | v1.4 | P90M20/step5000 | 指定源，2.0 g/s 论文工况 | 27 kW / 2.0 g/s | 初筛通过 |
| `06_Paper_70kW_2gs` | v1.4 | P70M20A/step5000 | 指定源，2.0 g/s 论文工况 | 21 kW / 2.0 g/s | 初筛通过 |
| **`07_Extend27_FrozenRF_Stable_27kW`** | **v1.5** | **R2Stabilized5000** | **冻结 RF 焦耳热＋冻结洛伦兹力（mode2，非实时 σ(T)）** | **27 kW / 1.8 g/s** | **主目标与数值验收通过，网格验证及局部温度对照未全通过** |

> v1.5 另有两个“通过了但不同层级”的分支：`R1FrozenHeat`（冻结 RF 热、无力，RMSE 107.2 K、5/5 落棒）留在 `experiments/Extend27/R1FrozenHeat/`；`R3LiveCoupled`（全实时 σ(T) 反馈，RMSE 125.7 K、4/5 落棒）在 `experiments/Extend27/R3LiveCoupled/`，**严格验收未通过，不作稳定运行入口**。

## 通用运行规则（所有 FINAL 包）

- Fluent 2024 R2，2D、Double Precision、**单计算进程**；把目标文件夹复制到新的全 ASCII 工作目录（例如 `D:\ICP_Runs\xxx`）；Read Case & Data 后**重新编译**包内两份 C，**不初始化**，不复制 `libudf`。
- 每个包的两份 C、Case、Data 必须成对使用；先跑 20 步建立 UDF 状态，再核对实际入口流量、P7/P20 和原生质量/能量收支；不要套旧 `control_state` / D3 流程。
- 原始配对场与失败现场保留在 `experiments/`，二进制场、`libudf`、日志不进入 Git（`v1/` 除明确跟踪的说明/报告外均为本机原始资料）。
- 唯一状态页是 [`docs/CURRENT_STATUS.md`](../docs/CURRENT_STATUS.md)；v1.4 对外基线不变，v1.5 仅作内部迭代追踪。