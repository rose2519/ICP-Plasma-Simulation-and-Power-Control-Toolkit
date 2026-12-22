# R3LiveCoupled_Unstable：全实时 σ(T) 耦合最终场（不可当稳定算例）

> **一句话**：这是 `v1.5/Extend27` 里 R3 全实时 σ(T) 耦合的唯一最终场，直接打开 `R3LiveCoupled_Final.cas.h5` + `R3LiveCoupled_Final.dat.h5` 即可查看；**它没有通过严格稳态验收，仅用于看形态/复现极限环，不要当稳定结果引用或继续跑生产算例**。
> 稳定运行入口仍为 [`../../FINAL/07_Extend27_FrozenRF_Stable_27kW/`](../../FINAL/07_Extend27_FrozenRF_Stable_27kW/README.md)；完整报告见 [`../Extend27/REPORT.html`](../Extend27/REPORT.html)。

## 为什么原始目录里有一堆 case？

原始现场 `v1/experiments/Extend27/R3LiveCoupled/` 里的 `step200/400/.../5800`、`phase4_step*.cas.h5`、`final.cas.h5` 都是**同一次 5800 步计算的自动检查点和阶段存档**，不是不同模型或不同工况：

- 前 800 步是实时反馈从 0→0.25→0.5→0.75 的分段 ramp，每 200 步存一次阶段场；
- 后 5000 步是 `fb_heat=fb_force=1` 的全实时段，每 1000 步存检查点，结束时另写 `final.cas/dat.h5`；
- 所以文件多只是 Fluent 迭代存档策略，保留它们是为了追溯，不需要逐个打开。

本目录只保留最干净的最终一对 Case/Data，并把运行必须的 UDF、冻结基准源、control、网格清单放在一起。

## 先打开哪个

| 用途 | 文件 |
|---|---|
| **查看最终流场（推荐直接打开）** | `R3LiveCoupled_Final.cas.h5` + `R3LiveCoupled_Final.dat.h5` |
| Fluent 里重编译 UDF | `main_udf.c` + `air_property_0_1atm.c` |
| 控制参数 | `control.txt`（mode=3，fb_heat=fb_force=1，power=27000，27 kW，0.0018 kg/s） |
| mode3 实时反馈的冻结基准源 | `frozen_rf.csv`、`frozen_meta.txt`（control 已改为本目录相对路径） |
| 核对网格/版本 | `mesh_manifest.csv`、`manifest.json` |
| 迭代历史与末步收支 | `iteration_history.csv`、`native_balance_final.txt` |

## 打开/重算方法

1. 把整个目录复制到一个新的 ASCII 路径（不要直接在 `experiments` 原始现场覆盖）。
2. Fluent 2024 R2，2D、Double Precision、**1 个计算进程**；读取 `R3LiveCoupled_Final.cas.h5`，再读取同名前缀 `R3LiveCoupled_Final.dat.h5`。
3. 用包内两份 C 重新编译 UDF（不要复制旧 `libudf`），不要初始化，先走 20 步让 UDF 读入 `control.txt` 和冻结源。
4. 继续迭代会延续 R3 的实时反馈极限环；**不要把它当成稳态算例继续跑 5000 步并宣称收敛**。

## 这个场到底是什么状态

- 轮次：R3LiveCoupled，5800 步，mode 3（全实时 σ(T) 反馈，`rf_every=8`），27 kW，0.0018 kg/s，单温 LTE、层流、Q01 壁面、原后腔几何。
- 形态结果：L5000=813.3 mm；662 mm 五点 RMSE 125.7 K、4/5 落棒；`P7=P20=27000 W`；662 mm 热区面积 1.52e-3 m²（G0AR 的 1.81 倍）；249 mm 近轴偏热 +7.2%。这些支持“流场/热流形态基本对”。
- **不通过项**：约 760 步准周期极限环；末 1000 步 I 399.0–416.4 A（4.25%）、Umax 226.1–259.4 m/s（13.42%）、Hout 23799–26248 W（9.71%）；原生热差 248.4 W、质量差 -3.40e-6 kg/s。`R3RF1`（每步刷新）、`R3Omega02`、`R3FixedI`、`R3DiagLiveHeat` 等诊断都未消掉振荡；真实瞬态验证尚未完成。
- 结论：不能把 760 步迭代周期当成物理 E–H 模式周期；本包只作失败证据/形态参考，**未发布到 `src/udf`，不打稳定标签**。

## 文件哈希

| 文件 | SHA-256 |
|---|---|
| `R3LiveCoupled_Final.cas.h5` | `1f4b6780523fd2eb4514e587cbf75af95414b318d30cb0aed1a12e16d16b7def` |
| `R3LiveCoupled_Final.dat.h5` | `6f131e61a778b49799b030c368f22aace322287a7026b076edc398d7e5290bc9` |
| `main_udf.c` | `53dd30b431ae085e9da07419e8d30620c871b52484fb241b49b813eb1b094f78` |
| `air_property_0_1atm.c` | `8676b4525a3363f24ad21e9b4d9238b67b8c1e722f31bf717a657f674dfd5124` |
| `frozen_rf.csv` | `4cbcac1607ea877342b513db5dcce92ce25ee54d269de2b4ae281b95e95fcf23` |
| `frozen_meta.txt` | `f41d2b3a2d0098e9ce1c2a18fb1d9ed07834583fc5e14e7cdbd722f7b0a5a973` |
| `control.txt` | `0f2ffe8da450ad6a573a7ee748177267b3e4695b42aac7209999562b12bd296b` |
| `mesh_manifest.csv` | `7943ae593a9feaa5c56451cb2cc5e596362a7df0f1899e647c2d05c3884f20f3` |

- 原始全量检查点与日志仍在 `v1/experiments/Extend27/R3LiveCoupled/`，不入 Git。
- 报告与图：`v1/1.5/Extend27/REPORT.html`、`REPORT.md`、`figures/`。
- 返回：[v1.5 导读](../README.md) · [v1 总体导览](../../README.md)。