# ICP Plasma Simulation and Power Control Toolkit

Ansys Fluent 二维轴对称单温空气等离子体研究。计算域包含放电管和后腔体。

**先看 [当前状态](docs/CURRENT_STATUS.md)**，再按 [C90 运行说明](cases/C90/README.md) 续算。完整的[试验报告](docs/C90_REPORT.md)给出电流变化、能量账和与论文的偏差。

![C90 单元温度、实际热源与速度](docs/assets/c90_field.png)

## 版本和数据

- [当前源码](src/udf/)只取 `main_udf.c` 和 `air_property_0_1atm.c`。C90 需要 2ddp、1 个计算进程、2 个存储用 UDS 和 23 个 UDM，必须读配套热场。
- [算例配方](cases/C90/)包含运行、场积分、电磁复算脚本及输入指纹。Git 不包含网格或 cas/dat。仅克隆仓库无法从零点火。
- [项目地图](docs/REPO_LAYOUT.md)和[接手规则](AGENTS.md)说明本地材料的位置、运行隔离和发布办法。
- [版本记录](docs/VERSION_HISTORY.md)保留失败路线。历史 [v1.0](docs/V1.0_REPORT.md)、[v1.1](docs/V1.1_REPORT.md)、[v1.2](docs/V1.2_LONG_RUN.md)、[编译笔记](docs/PITFALLS.md)和[参考工程评审](docs/EXTERNAL_UDF_REVIEW.md)结合各自版本阅读。
