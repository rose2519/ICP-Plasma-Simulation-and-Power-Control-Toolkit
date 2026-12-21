# Extend27 27 kW 单温 LTE／层流分步恢复电磁验收报告

**日期**：2026-12-22　**分支**：`codex/chamber15-single-temperature`　**参考父场**：`v1/experiments/V1Final/G0AR/step5000`（0.0018 kg/s、300 K、10 kPa、单温 LTE、层流、Q01 壁面、原带后腔几何、同网格、诊断频率 1.76 MHz）

> **结论先行**：R1（冻结 RF 热形状、无力）与 R2Stabilized5000（冻结 RF 热形状＋全量冻结洛伦兹力、低 CFL/URP 数值稳定化）已把 5000 K 连通区从炬管连续延伸到 811–813 mm 附近，662 mm 五点 RMSE 分别 107.2 K（5/5 落棒）和 155.5 K（4/5 落棒），数值守恒与末 1000 步稳定验收通过。R3LiveCoupled（全实时 σ(T) 反馈）下游形态、热流宽度与能流均达到主目标，但存在约 760 步准周期的实时反馈振荡，导致末 1000 步 I/Umax/Hout 跨度、原生热差与质量差未过严格验收；`R3RF1`、`R3Omega02`、`R3FixedI`、`R3DiagLiveHeat` 等诊断均未消除振荡。**因此本轮不将 R3 作为“通过验收版本”发布到 `src/udf`，只交付完整证据链、图件、脚本、失败记录与下一项可证伪假设。**

## 1. 参考输入与源码哈希

| 文件 | SHA-256 |
|---|---|
| G0AR `step5000.cas.h5` | `10d9b1be38a971c4a7400d35b3a9a18e7c4898ed0132f4932144e5d13ff7c894` |
| G0AR `step5000.dat.h5` | `8a7c95a93acbd591330dfa4dac9529072d81adee69160227a019bdb0998cba80` |
| `Extend27/code/main_udf.c`（当前版，R3RF1/R1Restart5000 使用） | `fdb5f211195d25d02a81dee1091877120e4ef0df43898143c036989a367ec158` |
| `Extend27/code/main_udf.c`（R0–R3LiveCoupled 使用版，无 live_omega 松弛块） | `53dd30b431ae085e9da07419e8d30620c871b52484fb241b49b813eb1b094f78` |
| `Extend27/code/air_property_0_1atm.c` | `8676b4525a3363f24ad21e9b4d9238b67b8c1e722f31bf717a657f674dfd5124` |

> 当前源码仅比 R0–R3LiveCoupled 版增加 `live_omega` 场松弛块（默认 1.0 时与原逻辑等价），R1Restart5000 使用当前版且 `live_omega=1.0`；R3RF1 使用当前版并保持默认松弛。两次源码差异见 `git`/本地 `Extend27/code/main_udf.c` 与各工况目录内 `main_udf.c`。完整配对场哈希见 [`REPORT/PAIRED_FIELD_HASHES.csv`](PAIRED_FIELD_HASHES.csv)。

## 2. 计算工况与机制链

| 工况 | 父场 / 模式 | 物理含义 | 步数 | 结果摘要 |
|---|---|---|---:|---|
| `R0PrescribedDiag` | G0AR / mode0 | 指定源零改动对照＋旁路 live RF 诊断并保存冻结源 | 5000 | 与 G0AR 完全一致；P7=P20=27000 W，I=560.59 A，K=0.085915 W/A²；冻结源 q 峰 855.7 MW/m³（x=83.8 mm, r=12.2 mm），q 重心 x=88.9 mm, r=17.4 mm |
| `R1FrozenHeat` | G0AR→frozen source / mode2 | 用一次 G0AR 场 RF 解冻结 q 形状，λ=0→0.25→0.5→0.75→1，无力 | 5800 | 主目标达成；壁损 84–110 mm 仅 1.04 W，110–249 mm 1145 W；662 mm RMSE 107.2 K、5/5 落棒；249 mm 近轴温度比 G0AR 高 14.0%（建议 ±5% 未达） |
| `R2FrozenForce` | R1 / mode2 | 沿用冻结 q，逐步加全量冻结洛伦兹力 | 5800 | 出现周期振荡，末 1000 步 Tmax/Umax/Hout 跨度 2.45/10.86/6.09%，原生热差 807.4 W，未收敛 |
| `R2DiagPrescribedForce` | G0AR / mode0+冻结力 | 指定源＋冻结力，2×2 对照之一 | 2000 | Tmax 稳定但原生热差 -402 W；下游 RMSE 263 K；说明力不是唯一来源 |
| `R2DiagAxialOnly` | R1 / mode2 | 冻结 RF 热＋仅轴向力 | 2000 | Tmax 降到 9203 K、Umax 152 m/s，原生热差 -2692 W，不稳 |
| `R2DiagRadialOnly` | R1 / mode2 | 冻结 RF 热＋仅径向力 | 2000 | 强振荡，L5000 仅 648 mm，RMSE 838 K、0/5 落棒；**径向洛伦兹力是冻结热/力组合失稳主因** |
| `R2LowCFL` | R2FrozenForce final | CFL2、pv压力/动量 URF0.2 | 1500 | Tmax/Umax 基本稳，但原生热差 +526.6 W |
| `R2StabBF` | R2LowCFL final | 再加 body-force URF0.2 | 1500 | 原生热差 -0.624 W，Tmax/Umax 稳定 |
| `R2Stabilized5000` | R2StabBF final | 同稳定化设置再跑 5000 步 | 5000 | 原生热差 -2.28e-6 W、质量差 6.2e-13 kg/s，末 1000 步关键量跨度≈0；L5000=813.3 mm，662 RMSE 155.5 K、4/5 落棒 |
| `R3LiveCoupled` | R2Stabilized5000 / mode3 | fb_heat/fb_force 0→0.25→0.5→0.75→1 后 5000 步全实时 σ(T) 耦合 | 5800 | 下游主目标达成：L5000=813.3 mm、662 RMSE 125.7 K、4/5 落棒、P7=P20=27000 W；但末 1000 步 I/Umax/Hout 跨度 4.25/13.42/9.71%、原生热差 248.4 W、质量差 -3.40e-6 kg/s |
| `R3Omega02` | R3StabStrong / mode3 | 实时 RF 场时间松弛 live_omega=0.2 | 1500 | Tmax 振幅降至约 4 K，但 I/Umax/Hout 周期仍在（末 1000 步 2.35/10.47/9.57%），原生热差 -1286.7 W |
| `R3FixedI` | R3StabStrong / mode3 | 固定电流 407.6 A | 2000 | K/P 仍周期振荡，不能消除热形状反馈振荡 |
| `R3DiagLiveHeat` | R3StabStrong / mode3 | 仅活热源、冻结力（按 I² 缩放） | 1200 | 仍振荡/漂移，证明**仅实时热源形状反馈已足以失稳** |
| `R3DiagLiveForce` | R3StabStrong / mode3 | 冻结热源、仅活力 | 1200 | 因父场与冻结热源不匹配大幅漂移，仅作机制旁证 |
| `R3RF1` | R3LiveCoupled / mode3 | 每 1 步刷新 RF（对照默认每 8 步） | 1200 | 周期仍存在；下游 RMSE 115.5 K、5/5 落棒，但原生热差 -384.7 W、质量差 +5.73e-6 kg/s；**刷新频率不是唯一原因** |
| `R1RefreezeDiag_partial` | R1 final / mode2 重新从 R1 场取一次 live RF 再冻结 | 诊断：并非同源重启 | 586（中止） | 新冻结源 K=0.0819 W/A²、I=574.2 A、Tmax≈11041 K；说明运行器 mode2 未显式载入同一冻结文件时会在启动时从父场重算一次 RF 形状，不能拿它做同源重启 |
| `R1Restart5000` | R1FrozenHeat final / mode2 + 同一 `frozen_rf.csv`，`--schedule 1:0:0:0:5000` | 新进程同源重启 5000 步 | 5000 | I=560.593 A、K=0.0859148 W/A²、Tmax=11572.927653 K、Hout=25467.4 W；与 R1 末步一致到 <1e-6 K；RMSE 107.183 K，L5000=813.3 mm，原生热差 1.66e-7 W、质量差 -1.55e-14 kg/s，通过 5000 步复算 |
| `R1WrongScheduleDiag_partial_2/3` | R1Restart 调试中间态 | 参数错误：`--steps` 覆盖了 `--schedule`，实际 λ=0（指定源） | <1000（中止） | 仅作失败/参数校验记录，不参与物理结论；已用 λ=1 的 `R1Restart5000` 替代 |

## 3. 后腔延伸主目标与下游指标

同色标全域温度场见 `figures/fig1_temperature_full_same_scale.png`，炬管局部等温线见 `figures/fig2_torch_zoom_isotherms.png`，轴向近轴温度与 662 mm 径向曲线见 `figures/fig3_axial_radial_curves.png`，其余测站径向曲线见 `figures/fig3b_radial_profiles_stations.png`。

| 工况 | L4500 / L5000 / L5500 (mm) | 近轴 T @249/460/662/811 K | 662 mm 热区面积 m² | 662 mm 正向显焓流 W | 662 mm RMSE K | 662 mm bias K | 落棒数 | 662 mm r=3 mm T K |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| G0AR | 813.3 / 813.3 / 561.5 | 6404 / 5702 / 5326 / 5063 | 0.00084 | 22951 | 242.3 | -222.6 | 2/5 | 5323 |
| R0 | 813.3 / 813.3 / 561.5 | 6404 / 5702 / 5326 / 5063 | 0.00084 | 22951 | 242.3 | -222.6 | 2/5 | 5323 |
| R1 | 813.3 / 813.3 / 680.9 | 7302 / 5942 / 5537 / 5286 | 0.00152 | 25451 | **107.2** | +51.3 | **5/5** | 5534 |
| R2FrozenForce | 813.3 / 813.3 / 729.8 | 8361 / 6002 / 5629 / 5327 | 0.00240 | 26561 | 175.2 | +147.2 | 4/5 | 5626 |
| R2Stabilized5000 | 813.3 / 813.3 / 724.8 | 8383 / 6039 / 5614 / 5363 | 0.00240 | 26086 | 155.5 | +125.4 | 4/5 | 5611 |
| **R3LiveCoupled** | **813.3 / 813.3 / 657.5** | **6865 / 5974 / 5498 / 5270** | **0.00152** | **23971** | **125.7** | **-65.7** | **4/5** | **5495** |
| R3RF1 | 813.3 / 813.3 / 680.9 | 7221 / 5867 / 5532 / 5289 | 0.00152 | 26104 | 115.5 | +57.9 | 5/5 | 5529 |

**热源与流场形态**：R1/R2 冻结源峰值 855.7 MW/m³ 位于 x=83.8 mm、r=12.2 mm，重心 x=88.9 mm、r=17.4 mm；R3 实时 RF 的源峰 530.1 MW/m³，重心回移到 x=68.3 mm、r=18.3 mm（R3RF1 为 x=65.6 mm、r=18.3 mm），仍明显比原 C90 更靠炬管入口、也更靠轴心。R3 的 q、力原始场与施加载荷场在最终场中同一（`raw=applied`，UDM21/22=UDM9/8），P7=P20=27000 W，洛伦兹功约 5.4 W，远小于原生热差 248 W，说明大差额来自未收敛/瞬态储能，不是力功项。

**径向区间验证**：在 249/460/662/811 mm，R1/R2Stabilized/R3 的 5000 K 等面积半径和正向显焓流均 ≥ G0AR 的 90%（见 `criterion_status.json` 与 `R3LiveCoupled/analysis/analysis.json` 的 `acceptance_vs_G0AR`）；R3 的 662 mm 热区面积 1.52e-3 m²，是 G0AR 的 1.81 倍，热区为连通单峰、非环形细丝。代价是 249 mm 近轴温度普遍偏热：R1 +14.0%、R2Stabilized5000 +30.9%、R3LiveCoupled +7.2%，均超过任务书建议的 ±5% 筛选线；这属于“更宽更热”而非变冷，需在报告中单列。

**分段热量账**：`figures/fig4_segment_heat_ledger.png` 与 `analysis.json` 的 `segment_energy_ledger`。G0AR 壁损 84–110 mm 247.5 W、110–249 mm 3271.4 W、249–460 mm 367.4 W；R1 对应 1.04/1145.1/391.1 W；R2Stabilized5000 为 0.73/604.3/299.3 W；R3LiveCoupled 为 14.2/1377.1/363.4 W。即恢复 RF 热源后，直管段壁损显著低于 G0AR，更多热量进入后腔；R3 因振荡快照出现分段能账残差（110–249 mm 约 -4.25 kW），与末 1000 步原生热差/质量差同源，不能作为稳态能量账。

![全域同色标温度](figures/fig1_temperature_full_same_scale.png)

![炬管等温线](figures/fig2_torch_zoom_isotherms.png)

![轴向与径向曲线](figures/fig3_axial_radial_curves.png)

![其余测站径向曲线](figures/fig3b_radial_profiles_stations.png)

![分段热账](figures/fig4_segment_heat_ledger.png)

## 4. RF / 力 UDM 与失稳证据

R3LiveCoupled 的实时 RF 源、σ(T)、施加/原始洛伦兹力 UDM 图见 `figures/fig5_rf_force_udm_maps.png`：焦耳热集中在线圈下 x≈50–90 mm、r≈10–25 mm 的近轴等离子体区，σ 峰约 4019.5 S/m；径向力方向向内，轴向力在线圈匝间换向。切换过程使用全域形状归一化（守恒归一），没有局部削热后回堆热点。

![RF 与力 UDM 图](figures/fig5_rf_force_udm_maps.png)

收敛与失败记录见 `figures/fig6_convergence_failures.png`、`figures/fig7_acceptance_status.png` 与 `REPORT/criterion_status.json`。R3 的关键事实：

- 末 1000 步 I 399.0–416.4 A（4.25%）、Umax 226.1–259.4 m/s（13.42%）、Hout 23799–26248 W（9.71%）、Tmax 11120.6–11152.7 K（0.29%）；周期约 760 步。
- `R3Omega02`（live_omega=0.2）把 Tmax 振幅压到约 4 K，但 Umax/Hout/I 周期仍在；`R3FixedI`（固定 407.6 A）仍振荡；`R3DiagLiveHeat`（仅活热源）仍振荡；`R3RF1`（每步刷新）仍振荡。四种独立手段（降低 CFL/URF、场松弛、固定电流、提高刷新频率）都不能消除振荡，说明它不是简单的“刷新间隔/控制电流”数值噪声，而是实时 RF 热形状与温度场构成的反馈环存在不稳定稳态/极限环。
- 任务书明确规定：检查点差额反复变化时转真实瞬态做时间步和统计窗口检验，稳态迭代振荡不能当作物理周期。本轮尚未完成真实瞬态验证；因此不能把约 760 步周期宣称为物理 E–H 模式振荡，也不能宣称 R3 已通过稳定验收。

![收敛与失败记录](figures/fig6_convergence_failures.png)

![验收阈值对照](figures/fig7_acceptance_status.png)

## 5. 严格验收对照（任务书“三项必须同时通过”）

| 验收项 | 阈值 | R1FrozenHeat | R2Stabilized5000 | R3LiveCoupled | 判定 |
|---|---|---|---|---|---|
| 长度 L5000 到 662 mm，最好 811 mm | ≥662 / 目标 ≥811 | 813.3 通过 | 813.3 通过 | 813.3 通过 | R1/R2/R3 主目标通过 |
| 662 mm 热区面积/等面积半径、正向显焓流保留 | ≥G0AR 90% | 面积 181%、焓流 111% 通过 | 面积 286%、焓流 114% 通过 | 面积 181%、焓流 104% 通过 | 通过 |
| 662 mm 五点 RMSE / 落棒 | ≤285 K、≥2/5、争取优于 242 K | 107.2 K、5/5 通过 | 155.5 K、4/5 通过 | 125.7 K、4/5 通过 | 通过 |
| 249/460/662 近轴温度相对 G0AR | 建议 ≤5% | 249 +14.0% 未达；其余通过 | 249 +30.9%、460 +5.9%、662 +5.4%、811 +5.9% 未达 | 249 +7.2% 未达；460/662/811 通过 | 建议项部分未达（均偏热） |
| 原生质量差 | ≤入口 1e-4 ≈1.8e-7 kg/s | 1.8e-13 通过 | 6.2e-13 通过 | 3.40e-6 未通过 | R3 失败 |
| 原生热差 | ≤135 W（目标功率 0.5%） | ≈0 通过 | ≈0 通过 | 248.4 W 未通过 | R3 失败 |
| P7/P20 偏差 | ≤0.1% | 通过（27000/27000） | 通过 | 通过（27000/27000） | 通过 |
| 末 1000 步 I/Tmax/近轴站/壁损跨度 | 建议 ≤0.5% | ≈0 通过 | ≈0 通过 | I 4.25%、Umax 13.42%、Hout 9.71% 未通过 | R3 失败 |
| 新进程同源重启 5000 步关键量偏差 | 建议 ≤1% | `R1Restart5000` 5000 步：T249/460/662/811 最大差约 2e-6 K（<1e-9 相对），RMSE 同为 107.183 K，原生热差 1.66e-7 W，通过 | R2StabBF→R2Stabilized5000 连续 5000 步已通过 | 未做（当前分支未稳定，不宜发布） | R1/R2 通过；R3 未做 |
| 网格敏感性（流体与 RF 辅助网格分别加密） | 近轴温度/输运 ≤2%，力场体积加权差 ≤5% | 未完成 | 未完成 | 未完成 | **本轮未完成，报告敏感性缺口** |

**最终判定**：在任务书允许的“先交付 27 kW 单温全耦合、后扩展高阶物理”范围内，R1/R2 已证明“冻结 RF 热 + 洛伦兹力”能够实现贯穿后腔 811 mm 的目标，并给出一组数值/守恒稳定的合格场；R3LiveCoupled 的实时反馈场在下游主目标、温度、RMSE、宽度和能流上已基本达到文献形态，但严格数值验收因实时反馈极限环未通过，因此 **R3 不发布规范源**。本轮已按任务书要求记录失败路径、分段热量账和下一项可证伪假设。

**网格与复算缺口**：本轮所有 Extend27 试样共用同一 8461 流体单元网格与同一 RF 辅助网格，尚未完成流体网格/RF 网格分别加密对照，因此任务书第三项“后腔与网格”不能整体宣称为全通过；下一阶段需在保持相同物理设置下做中/细网与 RF 辅助网格加密。`R1Restart5000`（λ=1、显式载入同一 `frozen_rf.csv/frozen_meta.txt`）在 5000 步后与 `R1FrozenHeat` 的 249/460/662/811 mm 近轴温度差 <2.1e-6 K、RMSE 均为 107.183 K、Tmax/I/Hout 完全一致，证明 R1 分支可干净复算；`R1RefreezeDiag_partial` 则说明若 mode2 未显式载入同一冻结文件，会在新父场上重新取一次 RF 形状（K 从 0.085915 变为 0.081900 W/A²，I 从 560.59 A 变为 574.17 A），后续重启必须显式锁定冻结文件。`R1WrongScheduleDiag_partial_2/3` 是 `--steps` 覆盖 `--schedule` 导致 λ=0 的参数校验失败记录，未进入任何结论。

## 6. 未闭合机制与下一项可证伪假设

1. **假设 H1（数值反馈 Hopf / 稳态迭代极限环，可被真实瞬态证伪）**：把 R3LiveCoupled 最终配对场切到真实瞬态，固定时间步（建议先用 `dt = 2e-5 s`、每步 15–20 内迭代）并保持 live RF 刷新与保护逻辑不变，连续积分至少覆盖 3–5 个观测周期；用 `Tmax/I/Umax/Hout/q重心` 的真实时间序列和窗口均值/方差检验。若真实瞬态下振荡衰减或周期消失，则约 760 步极限环是稳态伪迭代/反馈离散化产物；若真实瞬态仍呈同量级周期振荡且幅值不衰减，则说明当前 27 kW 单温闭环存在物理双稳态/热-电反馈振荡（需进一步区分 E–H 迟滞或热扩散振荡）。该试验可唯一区分“数值失稳”与“物理振荡”，是当前最优先、成本最低的证伪实验。
2. **假设 H2（稳态固定点线性不稳定，任何正欠松弛都不能收敛）**：若把 live RF 更新写成 T→σ(T)→q(T) 的离散映射，其固定点若具有模 >1 的特征值，则无论 live_omega=0.2 还是固定电流都不能收敛，这与现有结果一致。可证伪办法：保存 R3 周期内至少 8 个相位的 q/F/T 场，离线计算小扰动映射的谱半径；若谱半径 >1，则应改用 Newton/Anderson 加速或直接转瞬态，而不是继续调低松弛。
3. **假设 H3（径向力与冻结源组合是 R2 失稳触发，但实时热形状反馈是 R3 主导）**：已有 `R2DiagRadialOnly` 强振荡与 `R3DiagLiveHeat` 振荡支持；下一项可做“实时热 + 冻结力 vs 冻结热 + 实时力”各 2000 步对照，并在同一时刻记录 UDS A_r/A_z 与 σ 场的相位差，确认哪个反馈通道的增益更大。
4. **249 mm 偏热**：所有冻结/半实时路线在 249 mm 比 G0AR 高 7–31%，说明替换热源形状后直管出口段热流更集中；建议在不改功率的前提下对 q 的轴向分布做“仅轴向移动/仅径向展宽”的守恒对照，查是否由源重心前移（88.9 mm 对比 G0AR 67.5 mm）导致。这是诊断，不应直接作为最终补丁。

## 7. 复算文件与命令

- 统一 UDF：`code/main_udf.c`（mode0/2/3、live_omega、UDM21/22 原始力、守恒归一、STOP 保护）
- 运行器：`run_extend.py`（`--mode`、`--schedule`、`--load-frozen/--frozen-file/--frozen-meta`、`--flow-courant`、`--pv-pressure-urf`、`--pv-momentum-urf`、`--temperature-urf`、`--body-force-urf`、`--live-omega`、`--rf-every`、`--fixed-current/--current-set`）
- 后处理：`analyze_extend.py`（直接读配对场 HDF5，不依赖监测尾行）
- 图件与哈希：`make_report.py`；输出目录 `REPORT/`
- 代表性复算命令（PowerShell，单进程）：
  - R1 同源重启（注意不要同时给 `--steps`，否则会覆盖 `--schedule`）：`python run_extend.py --label R1Restart5000 --parent R1FrozenHeat/final --mode 2 --schedule "1:0:0:0:5000" --load-frozen 1 --frozen-file R0PrescribedDiag/frozen_rf.csv --frozen-meta R0PrescribedDiag/frozen_meta.txt`
  - R2 稳定化：`python run_extend.py --label R2Stabilized5000 --parent R2StabBF/final --mode 2 --schedule "1:1:0:0:5000" --flow-courant 2 --pv-pressure-urf 0.2 --pv-momentum-urf 0.2 --body-force-urf 0.2 --load-frozen 1 --frozen-file <frozen_rf.csv> --frozen-meta <frozen_meta.txt>`
  - R3 全实时：`python run_extend.py --label R3LiveCoupled --parent R2Stabilized5000/final --mode 3 --schedule "1:1:0:0:200;1:1:0.25:0.25:200;1:1:0.5:0.5:200;1:1:0.75:0.75:200;1:1:1:1:5000" --flow-courant 2 --pv-pressure-urf 0.2 --pv-momentum-urf 0.2 --body-force-urf 0.2`

> 所有失败/中止场（`R2FrozenForce`、`R2Diag*`、`R3Omega02*`、`R3FixedI`、`R3Diag*`、`R3RF1`、`R1RefreezeDiag_partial`、`R1WrongScheduleDiag_partial_2/3`）均保留各自目录、日志、控制文件和检查点；未通过的 R3 分支不得进入 `src/udf` 或对外 E19 基线汇报。