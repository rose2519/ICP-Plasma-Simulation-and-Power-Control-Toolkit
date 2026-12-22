# ICP Plasma Simulation and Power Control Toolkit

Ansys Fluent 二维轴对称空气等离子体研究，涵盖放电管与后腔的温度、流动、射频电磁场、焦耳热及洛伦兹力。当前单温研究采用老师认可的左侧全截面平均进气，主基准为 10 kPa、1.8 g/s，即 0.0018 kg/s。

## 当前进度与入口

| 要查的内容 | 入口与状态 |
|---|---|
| 两个核心问题的解决进度 | [后腔延伸与高流率点火复盘](v1/1.6/00_REVIEW/REPORT.md)，另有[图文版](v1/1.6/00_REVIEW/REPORT.html) |
| 唯一状态页 | [CURRENT_STATUS](docs/CURRENT_STATUS.md)，区分已验证结果和待执行研究 |
| v1.6 冷起与抗振荡 | [执行任务书](v1/1.6/00_TASKBOOK/TASKBOOK.md) · [29 页 PDF](v1/1.6/00_TASKBOOK/TASKBOOK.pdf)，处于规划阶段 |
| 本机算例与 UDF 怎么找 | [v1 总导读](v1/README.md)，每套场与匹配源码有明确入口 |
| 历史 27 kW RF 分步恢复 | [Extend27 报告](v1/1.5/Extend27/REPORT.md) · [复核意见](v1/1.5/Extend27/REVIEW.md) |
| 规范源码与运行约束 | [UDF 导读](src/udf/README.md) · [C90 历史热续算](cases/C90/README.md) · [项目地图](docs/REPO_LAYOUT.md) |

Q01 指定热源、冻结 RF 热源和两向力的稳定分支均已恢复后腔热流。完整实时电导反馈 R3 仍有持续迭代振荡，守恒与稳定验收未通过。高流率 300 K 冷起尚待验证，允许高斯或辅助热源点火，撤辅自持与持续辅助分别记录。已发现松弛参数未写入控制文件的缺口，旧 0.2 试验需要重验。

## 本机可运行包

| 路径 | 物理含义 |
|---|---|
| v1/FINAL/01_Q01_Prescribed_Stable | 27 kW 指定源，无实时 RF 与力，后腔基准 |
| v1/FINAL/07_Extend27_FrozenRF_Stable_27kW | 27 kW 冻结 RF 热与力，数值验收通过，网格与局部温度仍有研究限制 |
| v1/1.5/R3LiveCoupled_Unstable | 实时 RF 诊断场，未作为稳定版本放行 |

Case、Data、网格、libudf 等大文件仅在本机，GitHub 主要同步代码、说明、报告和数值证据。每套运行包内的两份 UDF 必须与场配套，不能把顶层 src/udf 的历史版本用于所有算例。Fluent 2024 R2、双精度、单计算进程，具体操作以各包 README 为准。

## 后续研究与历史

v1.6 先完成从 300 K 到目标流率的实时热、力闭环，单独结案持续振荡，验证独立冷起和新进程续算，再交付固定命名的稳定包。主线之后，分别形成 2019 实时电磁和 2014 指定源两份独立论文报告。

[版本记录](docs/VERSION_HISTORY.md)、[接手规则](AGENTS.md)和[历史 C90 报告](docs/C90_REPORT.md)保留先前路线。规范源码与旧标签按原有验收记录维护，当前文档更新不构成新的稳定版本。
