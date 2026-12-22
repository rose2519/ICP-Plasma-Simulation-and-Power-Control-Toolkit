# v1 从这里找算例、UDF 和报告

> **最新内部迭代 v1.5（2026-12-22，Extend27）：** 27 kW 单温 LTE/层流从指定源恢复到 RF 电磁耦合的验收包，见 [v1.5/Extend27/README.md](1.5/Extend27/README.md) / [REPORT.html](1.5/Extend27/REPORT.html)。R1（冻结 RF 热、无力）与 R2（冻结 RF 热＋冻结洛伦兹力，稳定化后）通过下游/守恒/稳定验收；R3 全实时 σ(T) 反馈下游达标但仍有约 760 步极限环，严格验收未通过，未发布 `src/udf`。v1.4.0 仍是当前对外基线。

**本轮已收尾归档，发布v1.4.0。** 打开 [START_HERE.html](START_HERE.html)。报告为 [HTML](RESULTS/V1Final/REPORT.html) / [PDF](RESULTS/V1Final/REPORT.pdf)，134页、131幅独立图、16组保存场、72,456条有效迭代记录。

## 六套本地配对场

以下均在`FINAL/`，每套自带同名前缀cas/dat、两份C、原生收支、完整迭代与哈希，不带libudf。

| 文件夹 | 来源 | 模型 | 沉积kW | 进气kg/s | 数值状态 |
|---|---|---|---:|---:|---|
| `01_Q01_Prescribed_Stable` | G0AR / step5000 | prescribed | 27 | 0.0018 | 通过初筛 |
| `02_C90_FullInlet_EM_Stable` | C90FullR / resumed400 | em | 30 | 0.0018 | 通过初筛 |
| `03_Q01_Medium_Grid` | G1R / step5000 | prescribed | 27 | 0.0018 | 通过初筛 |
| `04_Q01_Fine_Grid` | G2R / step5000 | prescribed | 27 | 0.0018 | 通过初筛 |
| `05_Paper_90kW_2gs` | P90M20 / step5000 | prescribed | 27 | 0.002 | 通过初筛 |
| `06_Paper_70kW_2gs` | P70M20A / step5000 | prescribed | 21 | 0.002 | 通过初筛 |

01是正式指定热源基准（无RF/洛伦兹解）；02是正常RF对照（原物性，物理适用性仍有限制）；03/04是网格敏感性研究场，不能据初筛宣布严格稳态或网格无关。05/06为2.0 g/s论文独立工况。完整LTE RF失败试验保留在experiments，不作稳态交付。

规范源：`../src/udf/q01_prescribed`、`../src/udf/c90_full_inlet`；旧v1.3.0顶层源与`1.3/C90_18`保留。中/细网格与2.0 g/s组只用各包自己的两份C，禁止混装。Fluent242、2D、Double Precision、1个计算进程；新ASCII目录读取Case & Data后重新编译，不初始化，先20步建立UDF状态。复算配方：[cases/V1Final](../cases/V1Final/README.md)。

`experiments/V1Final`及`experiments/Chamber15/C90Full*`保留原始证据，`RESULTS/V1Final/figures`为自绘图，CSV/JSON为数值证据。旧`1.0/1.1/v1.1.1`是历史工作台；`v1.1.1/original`与`reference`保留，不按同名文件判断版本。唯一状态：[CURRENT_STATUS](../docs/CURRENT_STATUS.md)。整包为`RESULTS/V1Final/V1_FINAL_Fluent242.zip`。
