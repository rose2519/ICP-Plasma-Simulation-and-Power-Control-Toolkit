# experiments：全部原始试验与证据（本机保留，二进制场不入 Git）

> 这里保留原始算例目录、配对场（`*.cas.h5/*.dat.h5`）、日志、控制文件、失败现场与各子目录自己的 `README.md` / `manifest.json`。**跑新算例不要直接在这里开工**；请先复制 `../FINAL/` 的稳定包到新的 ASCII 目录。

| 子目录 | 是什么 | 入口/状态 |
|---|---|---|
| `V1Final/` | v1.4 对外基线的原始试验（G0AR、Q01、G1R/G2R、P90M20、P70M20A、G0A 等） | v1.4 原始证据 |
| `Extend27/` | **v1.5 当前内部迭代的完整现场**：R0/R1/R2/R2Stabilized5000/R3LiveCoupled 及全部 R2/R3 诊断、失败/中止场、日志 | 见 [`Extend27/README.md`](../1.5/Extend27/README.md) 与 [`CASE_MATRIX.csv`](../1.5/Extend27/CASE_MATRIX.csv)；稳定包见 [`FINAL/07`](../FINAL/07_Extend27_FrozenRF_Stable_27kW/README.md) |
| `C90/` | 旧版全入口电磁（30 kW）及早期 C90 系列试验 | 历史；规范源 `src/udf/c90_full_inlet` |
| `Chamber15/` | Chamber15 几何/早期单温研究与 C90Full 系列 | 历史研究 |
| `Mesh14/`、`Mesh16/` | 指定源网格敏感性原始算例 | 历史研究 |
| `Paper14/` | 论文对标（Fujita 2008/2009 等）数据提取与算例 | 实验数据来源见 `../RESULTS/` 的 CSV |
| `RFPlan/`、`Study14/`、`UDS14/`、`V15Audit/` | 射频/能量路线、单温研究、UDS 存档、V15 审计的原始现场 | 历史审计，见 `../../docs/` 与 `../RESULTS/` |
| `Yu14Match/` | 对标 Yu 2014 带后腔论文的 Q01/QBase/QWall/QWallR 等算例 | 其中 QWallR 冻结场为 v1.4 部分来源 |

- **状态**：原始试验目录大多含独立 `README.md`/`manifest.json`；未逐一列出的小目录请以子目录内 README 为准。
- **注意**：`Extend27/R1RefreezeDiag_partial`、`R1WrongScheduleDiag_partial_2/3` 是已知参数/流程校验失败或中止记录，不作结果；`R3LiveCoupled`、`R3RF1` 等全实时场有约 760 步振荡，严格验收未通过。
- **返回**：[v1 总体导览](../README.md) · [当前状态](../../docs/CURRENT_STATUS.md)。