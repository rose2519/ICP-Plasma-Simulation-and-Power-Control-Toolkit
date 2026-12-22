# v1.5 Extend27：27 kW 单温 LTE／层流从指定热源恢复到 RF 电磁耦合的验收包

**位置**：`v1/1.5/Extend27/`（报告、图、分析摘要、脚本、关键监测记录；Git 可读）
**完整原始配对场（含 `*.cas.h5/*.dat.h5`、`libudf`、全部诊断目录与完整日志）**：仅本机 `v1/experiments/Extend27/`，不入 Git（二进制场/编译结果按项目规则不入库）。
**基线**：v1.4.0 / G0AR，27 kW，空气 10 kPa，1.76 MHz，入口 0.0018 kg/s、300 K，单温 LTE，层流，Q01 壁面，原带后腔几何，同网格（8461 个流体单元 / 全局 ID 3762–12222）。

## 先读什么（给其他 Agent 的最短路径）

1. **`REPORT.md` 或 `REPORT.html`**：结论、主指标表、验收对照、失败记录、下一项可证伪假设（HTML 内嵌全部图）。
2. **`README.md`（本文件）**：算例来源与区别、文件位置、复算方法。
3. **`CASE_MATRIX.csv`**：机器可读工况矩阵（父场、模式、相位、源码哈希、状态）。
4. **`analysis/<工况>-analysis.json`**：直接读配对场得到的验收指标（不用监测尾行代替物理量）。
5. **`data/<工况>-c90.csv`**：关键工况逐迭代监测记录（收敛/失败曲线用）。
6. **`code/`**：当前 UDF、物性、运行器、验收后处理与成图脚本。
7. **`PAIRED_FIELD_HASHES.csv`**：本地配对 `final.cas.h5/final.dat.h5` 的 SHA-256 与源码哈希。

## 一句话结论：现在算不算“加回 RF 的完整版跑通了”？

**不能算“完整实时 RF 版严格跑通”；准确说是三类分支都已经在 27 kW 下游热流上达到或接近目标，但只有 R1/R2 通过了严格数值验收，R3 实时反馈版未通过稳态/守恒严格验收。**

| 工况 | 电磁/RF 含义 | 5000 K 连通区 L | 662 mm RMSE / 落棒 | 原生热差 / 质量差 | 严格判定 |
|---|---|---:|---:|---:|---|
| G0AR | 指定热源（Q01），无 RF、无力 | 813.3 mm | 242.3 K / 2/5 | ≈0 / ≈0 | 历史参考场，非电磁解 |
| R0PrescribedDiag | G0AR＋旁路 live RF 诊断（不反馈、保存冻结源） | 813.3 mm | 242.3 K / 2/5 | 4.9e-9 W / ~2e-13 | 零改动对照通过；得到 I=560.59 A、K=0.085915 W/A²，冻结 q 峰 855.7 MW/m³ |
| R1FrozenHeat | 用 G0AR 场一次 RF 解冻结 q 形状；**力=0** | **813.3 mm** | **107.2 K / 5/5** | ≈0 / 1.8e-13 | **主目标/守恒/稳定/重启通过**；不是实时电磁，249 mm 偏热 +14.0% 超建议 ±5% |
| R2Stabilized5000 | 同一冻结 q＋**冻结洛伦兹力**（数值稳定化后） | **813.3 mm** | **155.5 K / 4/5** | ≈0 / 6.2e-13 | **主目标/守恒/稳定通过**；仍是冻结场，近轴温度 +5.4~30.9% 超建议 ±5% |
| R3LiveCoupled | **全实时 σ(T) 反馈 q 与洛伦兹力** | **813.3 mm** | **125.7 K / 4/5** | **248.4 W / -3.40e-6 kg/s** | **下游主目标通过，但严格稳定/能量验收未通过**：约 760 步极限环，末 1000 步 I/Umax/Hout 跨度 4.25/13.42/9.71% |

因此：
- 如果问题是“**仅把热源换成 RF 焦耳热形状、暂不求解洛伦兹力**，后腔热流能否恢复？”——R1 已跑通并复算通过（662 mm 107.2 K、5/5 落棒，优于 G0AR 242 K）。
- 如果问题是“**冻结 RF 热＋冻结洛伦兹力**能否恢复？”——R2 稳定化后跑通（662 mm 155.5 K、4/5 落棒），但数值上需 CFL2、pv URF0.2、body-force URF0.2 稳定分支。
- 如果问题是“**全实时 σ(T) 双向电磁耦合**是否严格稳态跑通？”——**没有**。R3 的瞬态/快照形态（813 mm、125.7 K、P7=P20=27000 W、q/力 raw=applied）已达到目标量级，但存在未消除的约 760 步周期振荡，原生热差 248.4 W（阈值 135 W）、质量差 -3.40e-6 kg/s（阈值 1.8e-7 kg/s），所以不得把 R3 标成“完整版严格验收通过”，也不得把 R3 源码发布到 `src/udf`。R1/R2 是冻结场分支，同样不是“完整实时电磁”。

## 算例区别、来源与文件对应

| 工况 | 父场 → 子目录 | 关键设置（相对父场唯一变化） | 源码 SHA-256（`main_udf.c`） | 本地场/分析位置 |
|---|---|---|---|---|
| G0AR | `v1/experiments/V1Final/G0AR/step5000` | 指定 Q01 热源，27 kW，无 RF 反馈、无力；全截面入口；单温 LTE/层流/Q01 壁面 | Q01 规范源 `306c06ce…` | `v1/experiments/V1Final/G0AR/` |
| R0PrescribedDiag | G0AR → `Extend27/R0PrescribedDiag` | mode0：指定源不变，旁路求解一次 live RF 并保存 `frozen_rf.csv`（不覆盖指定源） | `53dd30b4…` | `Extend27/R0PrescribedDiag/` |
| R1FrozenHeat | G0AR → `Extend27/R1FrozenHeat` | mode2：λ=0→0.25→0.5→0.75→1 把指定源替换为 R0 冻结 q；force=0；默认 CFL/URF | `53dd30b4…` | `Extend27/R1FrozenHeat/` |
| R1Restart5000 | R1FrozenHeat/final → `Extend27/R1Restart5000` | mode2，λ=1，**显式载入同一** `R0PrescribedDiag/frozen_rf.csv`，新进程 5000 步复算 | `fdb5f211…` | `Extend27/R1Restart5000/` |
| R2FrozenForce | R1FrozenHeat → `Extend27/R2FrozenForce` | mode2：同一冻结 q；force_lambda 0→0.25→0.5→0.75→1 加冻结洛伦兹力；默认 CFL10、body-force URF1 | `53dd30b4…` | `Extend27/R2FrozenForce/`（失败：周期振荡） |
| R2LowCFL | R2FrozenForce/final → `Extend27/R2LowCFL` | mode2，λ=1、force=1；flow Courant 2、pv 压力/动量 URF 0.2 | `53dd30b4…` | `Extend27/R2LowCFL/`（原生热差 +526.6 W，仍不达标） |
| R2StabBF | R2LowCFL/final → `Extend27/R2StabBF` | 在 R2LowCFL 基础上加 body-force URF 0.2 | `53dd30b4…` | `Extend27/R2StabBF/`（原生热差 -0.62 W） |
| R2Stabilized5000 | R2StabBF/final → `Extend27/R2Stabilized5000` | 同 R2StabBF 设置继续 5000 步，λ=1、force=1 | `53dd30b4…` | `Extend27/R2Stabilized5000/`（**正式稳定分支**） |
| R2DiagPrescribedForce | G0AR → `Extend27/R2DiagPrescribedForce` | 2×2 诊断：指定 Q01 源＋冻结力（热量不来自 RF） | `53dd30b4…` | `Extend27/R2DiagPrescribedForce/`（2×2 对照，仅诊断） |
| R2DiagAxialOnly | R1FrozenHeat → `Extend27/R2DiagAxialOnly` | 冻结 RF 热＋仅轴向力（force_r_scale=0） | `53dd30b4…` | `Extend27/R2DiagAxialOnly/`（诊断） |
| R2DiagRadialOnly | R1FrozenHeat → `Extend27/R2DiagRadialOnly` | 冻结 RF 热＋仅径向力（force_x_scale=0） | `53dd30b4…` | `Extend27/R2DiagRadialOnly/`（强振荡，定位径向力为触发） |
| R3LiveCoupled | R2Stabilized5000/final → `Extend27/R3LiveCoupled` | mode3：λ=1、force=1；fb_heat/fb_force 0→0.25→0.5→0.75→1 各 200 步后 5000 步全实时 σ(T) 反馈；CFL2/pv0.2/body-force0.2；默认每 8 步刷新 RF | `53dd30b4…` | `Extend27/R3LiveCoupled/`（**全实时正式场；下游达标，稳态未过**） |
| R3Omega02 | R3StabStrong → `Extend27/R3Omega02` | mode3；live_omega=0.2 对 q/F 场做时间松弛 | `fdb5f211…` | `Extend27/R3Omega02/`（诊断，周期未消） |
| R3Omega02Long | R3Omega02 → `Extend27/R3Omega02Long` | 同 R3Omega02 继续 3000 步 | `fdb5f211…` | `Extend27/R3Omega02Long/`（约 1533 步中止，未完成） |
| R3StabStrong | R3LiveCoupled/final → `Extend27/R3StabStrong` | CFL1、pv URF0.1、temperature URF0.1、body-force URF0.1 | `fdb5f211…` | `Extend27/R3StabStrong/`（诊断，周期幅度略减但未消） |
| R3FixedI | R3StabStrong/final → `Extend27/R3FixedI` | mode3，fixed_current=1，current_set=407.6 A | `fdb5f211…` | `Extend27/R3FixedI/`（诊断，恒流仍振荡） |
| R3DiagLiveHeat | R3StabStrong/final → `Extend27/R3DiagLiveHeat` | mode3，fb_heat=1、fb_force=0（活热源＋冻结力按 I² 缩放） | `fdb5f211…` | `Extend27/R3DiagLiveHeat/`（诊断，仅实时热形状已足以失稳） |
| R3DiagLiveForce | R3StabStrong/final → `Extend27/R3DiagLiveForce` | mode3，fb_heat=0、fb_force=1（冻结热源＋活力） | `fdb5f211…` | `Extend27/R3DiagLiveForce/`（父场不匹配导致漂移，仅旁证） |
| R3RF1 | R3LiveCoupled/final → `Extend27/R3RF1` | mode3，rf_every=1（每步刷新 RF，其余同 R3LiveCoupled） | `fdb5f211…` | `Extend27/R3RF1/`（诊断，周期未消；下游 RMSE 115.5 K、5/5 落棒，但原生热差 -384.7 W） |
| R1RefreezeDiag_partial | R1FrozenHeat/final → `Extend27/R1RefreezeDiag_partial` | mode2 未显式载入冻结文件，启动时从 R1 父场重新取一次 live RF 再冻结 | `53dd30b4…` | 586 步中止；仅证明复算必须显式锁定 `frozen_rf.csv`（K=0.0819、I=574.2 A），不作结果 |
| R1WrongScheduleDiag_partial_2/3 | R1Restart 调试 → 对应目录 | 误把 `--steps` 与 `--schedule` 同传，`--steps` 将 λ 覆盖为 0（指定源） | `fdb5f211…` | <1000 步中止；参数校验失败记录，不进入结论 |

**源码差异说明**：`53dd30b4…` 是 R0–R3LiveCoupled 使用版；`fdb5f211…` 是在其基础上增加 `live_omega` 场松弛块后的当前 `Extend27/code/main_udf.c`（默认 `live_omega=1.0` 时与原逻辑等价）。所有工况目录内均保留各自当时的 `main_udf.c`、`air_property_0_1atm.c`、`control.txt`、`manifest.json`、`c90.csv`，复算前先核对目录内源码哈希，禁止复制 `libudf`。

## 关键物理事实与失败原因（避免误读）

- **R0 的“指定源”和“RF 解”是两套槽位**：R0 最终场 UDM20（实际施加热源）仍为 Q01 指定源（峰 539.7 MW/m³，x=53.5 mm, r=0.8 mm）；UDM7 为旁路 live RF 原始焦耳热（峰 855.7 MW/m³，x=83.8 mm, r=12.2 mm；体积加权重心 x=88.9 mm, r=17.4 mm）。`R0PrescribedDiag/frozen_rf.csv` 保存的是后者，R1/R2 通过它把热源换成“同场 RF 一次解”的分布。
- **R1 是“只换加热形状”**：q 冻结在 G0AR 温度场对应的 RF 解，不随 R1 温度场更新，也不施加洛伦兹力；因此它不能证明“实时 σ(T) 反馈稳定”，只证明“给定正确 RF 热沉积形状，流场和能量方程可以把 5000 K 热流延伸到 811 mm 附近”。壁损 84–110 mm 仅 1.04 W、110–249 mm 1145 W，明显低于 G0AR 的 247.5/3271 W。
- **R2 是“冻结 q＋冻结力”**：力来自同一次 RF 解，固定不随场更新。初轮默认数值设置下出现周期振荡；2×2 与轴向/径向拆分表明径向力是冻结源/力组合的主要触发；CFL2 + pv/body-force 低松弛后稳定。R2 的稳定化只改数值参数，不改物理源/力。
- **R3 是“全实时 q(T) + F(T)”——真正的完整实时 RF 分支**：从 R2Stabilized5000 启动，实时用当前 σ(T) 解 RF，得到 q 与洛伦兹力并归一化到 27 kW；最终场 q/F raw=applied、P7=P20=27000 W、q 峰 530.1 MW/m³、重心回移 x=68.3 mm/r=18.3 mm。下游热流、温度、RMSE、宽度和能流均达到任务书主目标；但出现约 760 步极限环。`live_omega=0.2`、恒流 407.6 A、仅活热源（`R3DiagLiveHeat`）、每步刷新（`R3RF1`）都不能消除，说明仅实时 RF 热形状反馈已足以维持该极限环；目前尚未通过真实瞬态区分它是稳态迭代/反馈数值 Hopf 还是物理振荡。
- **R1/R2/R3 的 249 mm 近轴温度相对 G0AR 偏热 +14.0%/+30.9%/+7.2%**，均超过任务书建议 ±5% 筛选线（这是“更宽更热”而非变冷，报告中单列，不掩盖）。
- **网格缺口**：本轮所有 Extend27 工况共用同一条 8461 流体单元网格与 RF 辅助网格，尚未完成任务书要求的流体/RF 辅助网格分别加密对照；因此“后腔与网格”项不能整体称全通过。

## 复算命令（PowerShell，单进程，新 ASCII 目录）

工作目录必须是新的 ASCII 目录，运行器会复制父场与两份 C 并自动编译；不要复制旧 `libudf`：

```powershell
$py = "C:\Users\YANG\AppData\Local\Programs\Python\Python310\python.exe"
$p  = "D:\Research\01_Fluent_ICP_Project\v1\experiments\Extend27"

# R1 同源重启 5000 步（注意不要同时传 --steps，否则会覆盖 --schedule）
& $py "$p\run_extend.py" --label R1Restart5000 --parent "$p\R1FrozenHeat\final" `
  --mode 2 --schedule "1:0:0:0:5000" `
  --load-frozen 1 --frozen-file "$p\R0PrescribedDiag\frozen_rf.csv" --frozen-meta "$p\R0PrescribedDiag\frozen_meta.txt"

# R2 稳定化分支（继续 5000 步）
& $py "$p\run_extend.py" --label R2Stabilized5000 --parent "$p\R2StabBF\final" `
  --mode 2 --schedule "1:1:0:0:5000" --flow-courant 2 --pv-pressure-urf 0.2 `
  --pv-momentum-urf 0.2 --body-force-urf 0.2 `
  --load-frozen 1 --frozen-file "$p\R0PrescribedDiag\frozen_rf.csv" --frozen-meta "$p\R0PrescribedDiag\frozen_meta.txt"

# R3 全实时分支（注意 schedule 五段用分号分隔；勿传 --steps）
& $py "$p\run_extend.py" --label R3LiveCoupled --parent "$p\R2Stabilized5000\final" `
  --mode 3 --schedule "1:1:0:0:200;1:1:0.25:0.25:200;1:1:0.5:0.5:200;1:1:0.75:0.75:200;1:1:1:1:5000" `
  --flow-courant 2 --pv-pressure-urf 0.2 --pv-momentum-urf 0.2 --body-force-urf 0.2
```

后处理与成图：

```powershell
& $py "$p\analyze_extend.py" --stem "$p\R3LiveCoupled\final" --out "$p\R3LiveCoupled\analysis"
& $py "$p\make_report.py"
& $py "v1\1.5\Extend27\build_report_html.py"
```

## 下一项可证伪实验（优先级最高）

1. **H1 真实瞬态核验**。真实瞬态是优先诊断。先核对UDF在物理步和内迭代中的刷新时序，采用至少三档时间步并收紧每步内迭代误差。dt=2e-5 s仅作候选起点，不能将760个稳态迭代换算成物理周期。运行足够长以辨认物理周期，再覆盖至少3–5个周期并检查统计量。振荡消失支持伪迭代机制；振荡持续只有在时间步、内迭代、网格和能量储存项检验通过后，才能支持当前模型的非定常解。不能仅据此证明物理双稳态或E–H转变。
2. **H2 耦合迭代映射核验**。欠松弛后的线性化特征值为 μ=1−ω+ωλ，判据是所有 |μ|<1。原映射谱半径>1本身不能证明任何正欠松弛均无效，例如λ=−2、ω=0.5给出μ=−0.5。实特征值λ>1才会使该简单凸组合对所有正ω不收敛。8个周期相位只能提供轨迹信息，不能直接获得完整耦合Jacobian。应在近似固定点周围做受控小扰动，包含流动、温度、壁面、力和控制状态。只有据此评估后才选择Anderson/Newton-Krylov或真实瞬态。
3. **网格敏感性**：固定物理设置，分别加密流体网格与 RF 辅助网格，对比近轴温度/输运量（建议 ≤2%）和力场体积加权差（建议 ≤5%）。

## 文件清单（本目录）

- `REPORT.md` / `REPORT.html`：完整验收报告（HTML 已内嵌 7 组图）
- `README.md`：本导读
- `CASE_MATRIX.csv`：工况矩阵（机器可读）
- `figures/fig1`–`fig7`：同色标全域/炬管局部温度、等温线、轴向/径向曲线、分段热账、RF/力 UDM、收敛与失败记录、验收阈值对照
- `analysis/`：`baseline_G0AR`、`R0PrescribedDiag`、`R1FrozenHeat`、`R2FrozenForce`、`R2Stabilized5000`、`R3LiveCoupled`、`R3RF1`、`R1Restart5000` 的 `analysis.json` 与 662 mm 径向 profile
- `data/`：上述关键工况的 `c90.csv`
- `logs/`：R0/R1/R2/R3/R3RF1/R1Restart5000 关键运行日志
- `code/`：`main_udf.c`、`air_property_0_1atm.c`、`run_extend.py`、`analyze_extend.py`、`make_report.py`
- `criterion_status.json`、`PAIRED_FIELD_HASHES.csv`（本地配对场 final 哈希与源码哈希）
