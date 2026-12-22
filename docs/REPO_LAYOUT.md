# 项目地图

## 当前研究与报告入口

- [项目总介绍](../README.md)汇总运行入口和已验证范围。
- [v1.6 问题复盘](../v1/1.6/00_REVIEW/REPORT.md)记录后腔延伸、冷起失败与持续起伏。
- [v1.6 任务书入口](../v1/1.6/README.md)用于下一阶段执行。Case/Data 和原始试验仍在本机，报告正文放在对应版本目录。
- 现有明确跟踪的 v1 导读和报告随 Git 同步，未跟踪的大文件及试验工作区继续本机保存。


[当前状态](CURRENT_STATUS.md)只维护一处。目录名与文件名都不能独立标识版本。引用 Git 文件带标签，引用运行结果带试验号、相对位置和哈希。

| 路径 | 性质 | 取用规则 |
|---|---|---|
| src/udf | Git 规范源 | 只编译顶层两个 C 文件，history 子目录为研究快照 |
| src/udf_lite、configs/E19_30kW.conf | 历史精简与 E19 配置 | 与 C90 不兼容 |
| cases/C90 | 可审查的配方、脚本、摘要、SHA-256 | 用于复算及交接，实际场在本地 |
| docs、docs/assets | 说明及图片 | 从 CURRENT_STATUS 进入，按标签读档 |
| external | 来源说明 | 不放第三方代码 |
| v0 | 早期调试现场，本地只读 | 版本映射看 v0/README.md。19_case_back 是历史质量流量扫描 |
| v1/1.0、v1/1.1 | 旧版工作台 | 1.1/run 下 V 系列每个目录分别配对日志与源码 |
| v1/v1.1.1 | 朋友交付和整理记录 | original 三版，inputs 输入，runs 旧操作卡，SOURCES.csv 和 OLD_RUNS.csv 区分同名源码，FLOW_SWEEP.csv 按 trn 分行 |
| v1/mesh/1/128.msh | 带后腔体的网格原件 | 保留。用已核对位置和区类型的热场算例 |
| v1/experiments/C90 | 试验原始证据 | A01 原版对照，B01 流量递增，Restart01 重启，Hold01 固定电流 |
| v1/1.3/C90_18 | 交付的可续算快照 | 从 B01 的 m18_3200 成对复制，禁止原地覆盖 |
| v1/reference、_misc | 本地隔离材料 | 前者含三套第三方工程。后者为 old_notes、github_prep、mcp_tools |

v0、v1、_misc 均未入库。代码仓库不能代替数据备份。桌面来源与历史现场不改名，避免破坏引用链。每个新试验应放入独立目录，另行备份配对场文件、日志和输入指纹。

## v1.4.0最终入口

`v1/START_HERE.html`与`v1/README.md`是本机导航；`v1/FINAL`按01–06编号区分正式指定源、电磁对照、中/细网格和2.0 g/s两工况。`src/udf/README.md`区分三套源码（含原v1.3.0顶层）。`cases/V1Final`包含指纹、复算、证据与分析恢复映射；Git不含大场。完整报告为`docs/V1_FINAL_REPORT.html/pdf`，源图在`docs/assets/v1final`。原目录和引用链保留，不按历史同名文件猜版本。
