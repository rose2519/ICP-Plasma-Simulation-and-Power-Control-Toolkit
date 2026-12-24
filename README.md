# ICP Plasma Simulation and Power Control Toolkit

## 从哪里开始

| 要找什么 | 入口 |
|---|---|
| 当前阶段、推荐基准、下一研究任务 | [项目状态](docs/CURRENT_STATUS.md) |
| 目录与版本 | [目录地图](docs/REPO_LAYOUT.md) · [版本记录](docs/VERSION_HISTORY.md) |
| 稳态续算与文件指纹 | [C90 算例](cases/C90/README.md) |
| 历史试验和验证 | [历史状态](docs/STATUS_ARCHIVE.md) |
| 新 Agent | [项目规则](AGENTS.md) |

代码和可审查说明按提交追溯。Case/Data、原始论文和个人研究资料按本机档案和授权渠道访问。

Ansys Fluent 二维轴对称空气等离子体研究，涵盖放电管与后腔的温度、流动、射频电磁场、焦耳热及洛伦兹力。当前单温研究采用老师认可的左侧全截面平均进气，主基准为 10 kPa、1.8 g/s，即 0.0018 kg/s。

## 当前进度与入口

| 要查的内容 | 入口与状态 |
|---|---|
| 项目问题及处理进度 | [项目问题总复盘（9类39项）](v1/1.6/00_REVIEW/REPORT.md)，另有[图文版](v1/1.6/00_REVIEW/REPORT.html) |
| 唯一状态页 | [CURRENT_STATUS](docs/CURRENT_STATUS.md)，区分已验证结果和待执行研究 |
| v1.6 冷起与抗振荡 | [执行任务书](v1/1.6/00_TASKBOOK/TASKBOOK.md) · [29 页 PDF](v1/1.6/00_TASKBOOK/TASKBOOK.pdf)，处于规划阶段 |
| 本机算例与 UDF 怎么找 | [v1 总导读](v1/README.md)，每套场与匹配源码有明确入口 |
| 历史 27 kW RF 分步恢复 | [Extend27 报告](v1/1.5/Extend27/REPORT.md) · [复核意见](v1/1.5/Extend27/REVIEW.md) |
| 规范源码与运行约束 | [UDF 导读](src/udf/README.md) · [C90 历史热续算](cases/C90/README.md) · [项目地图](docs/REPO_LAYOUT.md) |

Q01 指定热源、冻结 RF 热源和两向力的稳定分支均已恢复后腔热流。完整实时电导反馈 R3 仍有持续迭代振荡，守恒与稳定验收未通过。高流率 300 K 冷起尚待验证，允许高斯或辅助热源点火，撤辅自持与持续辅助分别记录。已发现松弛参数未写入控制文件的缺口，旧 0.2 试验需要重验。

## 问题处理范围

[完整问题台账](v1/1.6/00_REVIEW/REPORT.md#七项目完整问题台账39-项)与[可筛选CSV](v1/1.6/00_REVIEW/ISSUE_REGISTER.csv)共39项，分为入口与工况、热场与输运、电磁与源项、控制与稳定、冷起与接管、重启与数据身份、网格与边界、验收与文献、运行与交付9类。

涵盖功率与压力口径、Cp/焓一致性、壁损、近壁源峰、电导表交叉诊断、相量与力符号、P7/P20、参数传输、持续振荡、低温保护、限流接管、检查点错位、回流能量及数组容量。每项给出证据、方法、当前状态和原始依据。已发现的软件缺口会明确列为待修复，尚未验证的物理机制保留研究状态。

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
