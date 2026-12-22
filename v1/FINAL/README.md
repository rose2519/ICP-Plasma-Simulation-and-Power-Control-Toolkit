# FINAL：可直接运行的配对算例包（v1.4 六套 + v1.5 一套）

> **要运行最新严格验收通过的算例：进 [`07_Extend27_FrozenRF_Stable_27kW/`](07_Extend27_FrozenRF_Stable_27kW/README.md)**（27 kW，冻结 RF 热＋冻结洛伦兹力，Case/Data/两份 UDF/冻结源/网格清单齐全）。
> **要运行 v1.4 对外基线：进 [`01_Q01_Prescribed_Stable/`](01_Q01_Prescribed_Stable/README.md)**（27 kW 指定 Q01 热源，无 RF/力）。
> 返回：[v1 总体导览](../README.md) · [当前状态](../../docs/CURRENT_STATUS.md)。

每套均在各自文件夹内自带配对 `*.cas.h5` / `*.dat.h5`、两份 C 源码、原生收支、迭代记录、哈希与 `README.md`，**不带 `libudf`**。复制整包到新的 ASCII 工作目录即可运行。

| 文件夹 | 版本 | 来源 | 模型 | 沉积kW | 进气kg/s | 数值状态 |
|---|---|---|---|---:|---:|---|
| `01_Q01_Prescribed_Stable` | v1.4 | G0AR / step5000 | prescribed（无 RF/力） | 27 | 0.0018 | 初筛通过；对外基准 |
| `02_C90_FullInlet_EM_Stable` | v1.4 | C90FullR / resumed400 | 旧版全入口电磁（原物性） | 30 | 0.0018 | 初筛通过；旧 RF 对照，物理适用性有限 |
| `03_Q01_Medium_Grid` | v1.4 | G1R / step5000 | prescribed，中网格 | 27 | 0.0018 | 网格敏感性研究 |
| `04_Q01_Fine_Grid` | v1.4 | G2R / step5000 | prescribed，细网格 | 27 | 0.0018 | 网格敏感性研究 |
| `05_Paper_90kW_2gs` | v1.4 | P90M20 / step5000 | prescribed，2.0 g/s | 27 | 0.002 | 初筛通过 |
| `06_Paper_70kW_2gs` | v1.4 | P70M20A / step5000 | prescribed，2.0 g/s | 21 | 0.002 | 初筛通过 |
| **`07_Extend27_FrozenRF_Stable_27kW`** | **v1.5** | **R2Stabilized5000** | **冻结 RF 焦耳热＋冻结洛伦兹力（mode2；不是实时 σ(T)）** | **27** | **0.0018** | **严格验收通过：L5000=813.3 mm、RMSE 155.5 K、4/5 落棒、守恒稳定** |

说明：
- 01 是正式指定热源基准（无 RF/洛伦兹解）；02 是旧版正常 RF 对照（原物性，物理适用性仍有限制）；03/04 是网格敏感性研究场，不能据初筛宣布严格稳态或网格无关；05/06 为 2.0 g/s 独立工况。
- **07 不是全实时 RF**：它是 v1.5 中通过严格数值验收的“冻结 RF 热＋冻结力”稳定分支；全实时 `R3LiveCoupled` 下游形态达标但仍有约 760 步极限环，未通过严格验收，原始场在 `../experiments/Extend27/R3LiveCoupled/`，不要当稳定包运行。07 保留限制：近轴温度比 G0AR 偏热 +5.4~30.9%，未做网格加密；详见 `../1.5/Extend27/REPORT.html`。

## 通用运行规则

- Fluent 2024 R2，2D、Double Precision、**1 个计算进程**；新 ASCII 目录读取 Case & Data 后**重新编译包内两份 C**，不初始化，不复制 `libudf`，先跑 20 步建立 UDF 状态。
- 每个包的两份 C、Case、Data 必须成对使用，禁止混装；07 还必须保留同目录的 `frozen_rf.csv`、`frozen_meta.txt`、`mesh_manifest.csv`（控制文件已写相对路径）。
- 规范源：`../../src/udf/q01_prescribed`、`../../src/udf/c90_full_inlet`（v1.4）；旧 v1.3.0 顶层源与 `../1.3/C90_18` 保留。中/细网与 2.0 g/s 组只用各包自己的两份 C。07 的源码只在包内及 `../1.5/Extend27/code/`，**未发布到 `src/udf`**。
- 原始证据在 `../experiments/`（V1Final、Extend27 等），报告在 `../RESULTS/V1Final/` 与 `../1.5/Extend27/`；整包 v1.4 为 `../RESULTS/V1Final/V1_FINAL_Fluent242.zip`。
- 唯一状态：[CURRENT_STATUS](../../docs/CURRENT_STATUS.md)。