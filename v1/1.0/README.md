# 1.0：v1.0 早期工作台（历史只读）

- **是什么**：最早的 v1.0 算例与 UDF 底座，对应报告 [`report/V1.0_REPORT.md`](report/V1.0_REPORT.md)。
- **主要文件**：`case/icp_v1.cas.h5` / `icp_v1.dat.h5`（旧算例）；`udf/main_udf_v1.c`、`udf/air_property_0_1atm.c`（旧 UDF）；`run/`（编译/启动脚本与日志）；`logs/`（v0.20/v1 对比日志）；`_compat/`（兼容旧流程）。
- **怎么用**：仅作历史对照，**不要作为新算例起点**；当前稳定运行入口统一去 [`../FINAL/`](../FINAL/README.md)。
- **返回**：[v1 总体导览](../README.md) · [当前状态](../../docs/CURRENT_STATUS.md)。