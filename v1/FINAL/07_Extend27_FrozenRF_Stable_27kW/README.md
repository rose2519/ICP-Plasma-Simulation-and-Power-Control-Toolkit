# 07_Extend27_FrozenRF_Stable_27kW

**这是 v1.5 最新的“严格验收通过的稳定算例”文件夹：Case + Data + 两份 UDF 源码 + 冻结 RF 源文件齐全，复制本文件夹到新的 ASCII 工作目录即可运行。**

## 它是什么、不是什么

- **是**：27 kW、单温 LTE、层流、Q01 壁面、全截面入口（0.0018 kg/s、300 K、10 kPa）下，**冻结 RF 焦耳热 + 冻结洛伦兹力**（Extend27 mode 2，`lambda=1`、`force_lambda=1`、`load_frozen=1`）稳定分支。热源形状和力来自 G0AR 温度场对应的一次 live RF 解（`frozen_rf.csv`），运行中不随当前温度更新。
- **不是**：不是全实时 σ(T) 反馈。全实时分支是 R3LiveCoupled（`v1/experiments/Extend27/R3LiveCoupled/`），下游形态达标但有约 760 步极限环，严格验收未通过，**不要把它当作稳定算例运行**。
- **验收结果**：5000 K 连通区 L=813.3 mm；662 mm RMSE 155.5 K、4/5 落棒；原生热差 -2.28e-6 W、质量差 6.2e-13 kg/s；末 1000 步 I/Tmax/Umax/Hout 跨度≈0。详见 `../../1.5/Extend27/REPORT.html`。
- **保留限制**：249/460/662/811 mm 近轴温度相对 G0AR 偏热 +30.9%/+5.9%/+5.4%/+5.9%，超过任务书建议 ±5% 筛选线；未做网格加密对照。

## 文件清单与 SHA-256

| 文件 | 用途 | SHA-256 |
|---|---|---|
| `Extend27_R2_FrozenRF_Stable.cas.h5` | 配对 Case（来自 `v1/experiments/Extend27/R2Stabilized5000/final.cas.h5`） | `3e27d1ce176973e3986d5c7ec4ef0ea23e13b26dcc57f4d9aa10f5830dba8633` |
| `Extend27_R2_FrozenRF_Stable.dat.h5` | 配对 Data（来自同目录 `final.dat.h5`） | `7d6d03d051761ec45e2c0cf6bdc090c9aafcd000f374791e35263b55e28b9a78` |
| `main_udf.c` | Extend27 mode 0/2/3 UDF（本包用 mode 2；`53dd30b4…` 版，无 live_omega 块） | `53dd30b431ae085e9da07419e8d30620c871b52484fb241b49b813eb1b094f78` |
| `air_property_0_1atm.c` | LTE 空气物性表（`air_T/air_cp/air_k`） | `8676b4525a3363f24ad21e9b4d9238b67b8c1e722f31bf717a657f674dfd5124` |
| `frozen_rf.csv` | R0 从 G0AR 场旁路解出的冻结 RF q/力/矢势（8460 数据行，空格分隔；由 UDF 读取） | `4cbcac1607ea877342b513db5dcce92ce25ee54d269de2b4ae281b95e95fcf23` |
| `frozen_meta.txt` | 冻结元数据 `0.085914825502023145 560.59320056987724 27000`（K/I/P） | — |
| `mesh_manifest.csv` | UDF 网格清单校验（check_mesh=1 时必须同目录存在） | — |
| `control.txt` | 启动控制参数（mode 2、λ=1、force=1、27 kW、frozen 本地相对路径） | — |
| `manifest.json` | 原运行父场/源码/输出哈希记录 | — |
| `native_balance_final.txt` | 末态 Fluent 原生能量/质量收支 | — |
| `iteration_history.csv` | 原 5000 步 `c90.csv` 监测记录 | — |

## 怎么运行

1. 新建**全 ASCII 路径**的工作目录（例如 `D:\ICP_Runs\R2_Stable_Rerun1`），把本文件夹内所有文件复制进去；**不要复制 `libudf`**。
2. 打开 Fluent 2024 R2：2D、Double Precision、**1 个计算进程**；Read Case & Data（配对的两个 `.h5`）；重新编译 `main_udf.c`（与 `air_property_0_1atm.c` 成对，不能混用其他版本）。
3. 不初始化，直接继续迭代。先跑 20 步确认 UDF 状态；检查 `control.txt`、实际入口通量约 0.0018 kg/s、P7=P20=27000 W、原生质量/热差。
4. 若要 5000 步复算，可重复运行直到收敛/验收；该场末 1000 步已稳定，重启应保持 I=560.59 A、K=0.085915 W/A²、Tmax=11572.93 K、Hout=25467 W 附近。
5. 复算/重建脚本在 `../../1.5/Extend27/code/`；后处理用 `analyze_extend.py --stem <新目录的 final 或 stepN> --out <分析目录>`。

> 复算时 UDF 会读取当前工作目录的 `frozen_rf.csv` / `frozen_meta.txt`（已在 `control.txt` 改为本地相对路径）。不要移动或改名这两个文件。