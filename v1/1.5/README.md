# 1.5：v1.5 内部迭代（Extend27，2026-12-22）

> **状态：内部迭代，不是对外基线；对外仍为 v1.4.0。全实时 R3 严格验收未通过。**

- **主题**：27 kW、单温 LTE、层流、Q01 壁面、带后腔原几何，从指定热源（G0AR/Q01）分步恢复 RF 电磁：R0 对照/保存冻结源 → R1 冻结 RF 热 → R2 冻结 RF 热＋冻结洛伦兹力 → R3 全实时 σ(T) 反馈。
- **目录**：只有 [`Extend27/`](Extend27/README.md)，里面有：
  - [`Extend27/REPORT.html`](Extend27/REPORT.html) / [`REPORT.md`](Extend27/REPORT.md)：完整报告与图
  - [`Extend27/README.md`](Extend27/README.md)：给其他 Agent 的最短导读、算例来源/区别、复算命令
  - [`Extend27/CASE_MATRIX.csv`](Extend27/CASE_MATRIX.csv)：工况矩阵
  - `analysis/`、`data/`、`figures/`、`logs/`、`code/`
- **可直接打开查看的全实时场（不稳定，仅形态/失败证据）**：[`R3LiveCoupled_Unstable/`](R3LiveCoupled_Unstable/README.md)（已整理为一对 `R3LiveCoupled_Final.cas.h5` / `.dat.h5` + UDF + 冻结基准源，明确标注约 760 步极限环、严格验收未通过）。
- **可直接运行的稳定入口**：不在本目录，而是已按 FINAL 规范打包到 [`../FINAL/07_Extend27_FrozenRF_Stable_27kW/`](../FINAL/07_Extend27_FrozenRF_Stable_27kW/README.md)（冻结 RF 热＋冻结力，Case+Data+UDF 齐全）。
- **原始配对场**：本机 `../experiments/Extend27/`（不入 Git）。
- **返回**：[v1 总体导览](../README.md) · [当前状态](../../docs/CURRENT_STATUS.md)。