# Extend27：27 kW 单温 LTE／层流分步恢复电磁验收包

本目录是任务书“恢复电磁后，热流能否深入后腔？”的可追踪交付副本；完整原始场、`*.h5`、`libudf` 与全部诊断目录仍留在本机 `v1/experiments/Extend27/`，不进入 Git。

## 先读哪里

1. **结论与验收**：[`REPORT.md`](REPORT.md)（同内容浏览器版 [`REPORT.html`](REPORT.html)）
2. **数值指标 JSON**：`analysis/` 下各工况 `*-analysis.json`（由 `analyze_extend.py` 直接读配对场 HDF5 生成）
3. **逐迭代监测**：`data/*-c90.csv`（用于收敛/失败记录，不替代配对场物理量）
4. **配对场哈希**：[`PAIRED_FIELD_HASHES.csv`](PAIRED_FIELD_HASHES.csv)（本机 `v1/experiments/Extend27/` 下对应 `final.cas.h5/final.dat.h5`）
5. **源码与脚本**：`code/main_udf.c`、`code/air_property_0_1atm.c`、`code/run_extend.py`、`code/analyze_extend.py`、`code/make_report.py`
6. **图件**：`figures/fig1`–`fig7`；运行日志摘录：`logs/`

## 一句话状态

- **R1FrozenHeat**：冻结 G0AR 场一次 RF 解（q 峰 855.7 MW/m³、重心 x=88.9 mm/r=17.4 mm）作为 27 kW 热源、无力；5000 K 连通区 L=813.3 mm，662 mm RMSE=107.2 K（5/5 落棒），原生热差≈0；R1Restart5000 同源重启 5000 步与 R1 末步近轴温度差 <2.1e-6 K，复算通过。249 mm 近轴温度比 G0AR +14.0%（超过建议 ±5%）。
- **R2Stabilized5000**：冻结源 + 全量冻结洛伦兹力，CFL2、pv URF0.2、body-force URF0.2 稳定分支；L=813.3 mm、RMSE=155.5 K（4/5 落棒），原生热差 -2.3e-6 W、质量差 6.2e-13 kg/s，末 1000 步跨度≈0；近轴温度偏热 +5.4~30.9%。
- **R3LiveCoupled**：全实时 σ(T) 反馈；L=813.3 mm、662 mm RMSE=125.7 K（4/5 落棒）、P7=P20=27000 W；但存在约 760 步极限环，末 1000 步 I/Umax/Hout 跨度 4.25/13.42/9.71%、原生热差 248.4 W、质量差 -3.40e-6 kg/s，**严格验收未通过，不发布 `src/udf`**。
- **未完成**：流体/RF 辅助网格加密对照；R3 真实瞬态验证（用于区分数值反馈 Hopf 与真实物理振荡，下一项首要可证伪实验）。