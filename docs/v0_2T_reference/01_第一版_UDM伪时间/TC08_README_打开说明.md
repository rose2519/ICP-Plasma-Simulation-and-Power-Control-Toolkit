# E19 30kW ICP — 最优版本（可直接用 Fluent 打开）

生成时间：2026-11-12 01:59:59
最优方案：A2 控制 + Coupled 压速耦合 + 能量松弛 0.5（B07 组合）
来源实验组：`B07_B06_Long15000`
完整验收：B07 15000 步完整验收 + B08 不同初始场重复验证，均 accept.all=true

## 一句话说明

本目录**自包含**：Case、Data、编译好的 UDF 库、控制器配置、监控定义、autosave 目录全都在。
只要把 Fluent 的**工作目录设为本文件夹**，打开 `E19_30kW_BEST.cas.h5` 再读
`E19_30kW_BEST.dat.h5`，即可直接 Run Calculation，不需要重新编译 UDF、不需要改求解器设置。

## 方式一（推荐，最稳）· GUI 手动打开

1. 启动 **ANSYS Fluent 2024 R2**，求解器选 **2D、Double Precision（2ddp）**。
2. 在 Fluent Launcher 里把 **Working Directory** 设成：
   `C:\Users\YANG\Desktop\ICP_30kW_Best_20261112`
3. `File → Read → Case` → 选 `E19_30kW_BEST.cas.h5`。
4. `File → Read → Data` → 选 `E19_30kW_BEST.dat.h5`（15000 步收敛末态）。
5. Console 里确认没有 `libudf ... not found` / `UDF library` 报错；UDF 已随 case 自动加载。
6. 直接 `Run Calculation` → 输入迭代步数 → Calculate。系统已在收敛稳态，会保持稳定。

> 若把工作目录设错，UDF 会找不到 `control_config.txt` / `control_state.txt`，
> autosave 也会写到别处。这是唯一需要留意的地方。

## 方式二 · 双击 `启动Fluent.bat`

脚本会先 `cd` 到本目录，再用 `v242_plain` 路径启动 Fluent（绕开本机 `fluent.exe` 的
RUNASADMIN 兼容性标记）并自动执行 `open_case.jou` 读 Case/Data。
若你的 Fluent 安装路径不同，改 bat 里的 `FLUENT` 变量即可。

## 已内置的设置（无需再改）

| 项目 | 值 |
|---|---|
| 控制器 | A2 = UDF v2 `DERATE_MODE=2`（线性降额）+ `POWER_FLOOR_FRAC=0.85` |
| 压速耦合 | **Coupled**（相对 E19 原始基准 SIMPLE 的关键改动） |
| 能量方程松弛 | 0.5（相对原始 0.7） |
| 其余松弛 / 离散 / 梯度 | 保持 E19 原始值 |
| 物理模型 | β 控制律、UDS 全场线性缩放、电导率表、2π 修正、1.7 MHz 等全部冻结未改 |
| 监控 | case 内置 10 个 report definitions，含 `P_udm7_W`（真实焦耳热积分口径） |

## 验收结果

见 `验证记录/最优组_metrics.json`。核心指标：0 次熄火、末 1000 步功率误差与 CV 远优于
验收线（≤0.5% / ≤0.1%）、无温度失控。详细全组对比与决策依据见 ICP_T 项目内的
`Optimization_Experiments/06_ClosedLoop_Debug_20261111/final_report.md`。

## 想从统一初始条件复现 15000 步？

1. 把 `start_8000.dat.h5` 复制/改名为 `E19_30kW_BEST.dat.h5`。
2. 把 `start_control_state.txt` 复制/改名为 `control_state.txt`。
3. `control_config.txt` 里的 `ITER_OFFSET 8000` 保持不变（此时日志迭代号自洽）。
4. 打开 case + 这个 data，跑 15000 步。

> 直接用默认的 `E19_30kW_BEST.dat.h5`（15000 步末态）时，`control_state.txt` 已是对应末态；
> `ITER_OFFSET 8000` 只影响日志里的迭代编号显示，不影响任何计算。

## 目录内容

- `E19_30kW_BEST.cas.h5 / .dat.h5`：最优 case + 收敛末态场
- `libudf/`：已编译 UDF 库（win64 / 2ddp host + node），**不要删**
- `udf_src/`：两个 UDF 源码 + 改动说明（GBK 编码，中文注释）
- `control_config.txt` / `control_state.txt`：控制器配置与状态（UDF 运行时读写）
- `autosave/`：case 内置的自动保存目录，缺失会让迭代对象失活，**不要删**
- `start_8000.dat.h5` / `start_control_state.txt`：统一初始条件复现起点
- `验证记录/`：指标、逐迭代控制日志、求解器同会话回读证据
- `open_case.jou` / `启动Fluent.bat`：可选自动打开入口

## 已知边界（如实标注）

- 所有达标实验均为**续算实验**：从 8000 步 30kW 稳态 Data 起跑，不是冷启动。
- 冷启动诊断结果见 `验证记录/冷启动诊断_C01.json` 与下节；它验证了**同一套配置**从纯冷态也能收敛。
- 切换到 Coupled 时存在一次性的启动瞬态温升，之后单调收敛，不属于周期性温度抖动。

## 为什么目录名是英文

实机验证发现 Fluent 2024 R2 无法从含中文字符的工作目录读取 Case（报 `File ... not found`，文件实际存在），属于 Fluent 的路径编码限制。因此交付目录使用纯 ASCII 名称；**请勿把整个文件夹改成中文名或放进中文路径下**，否则 UDF 库与 Case/Data 都会加载失败。目录内的中文说明文档不影响使用。


## 补充记录：冷启动独立验证 + 交付包实机核验（2026-11-12 02:20）

### 1. 冷启动（C01，真正的独立初始条件）

用户要求「清除计算数据、初始化、从冷态跑，检查有没有其他问题」。执行方式：
目录内不放任何 Data，driver 以 `--cold-start` 启动，删除历史日志/监控文件、
控制器状态复位为 `350 A / 300 K / 0 W`、`ITER_OFFSET=0`，执行 Fluent 标准初始化，
初始 UDM7 功率实测 **0 W**、温度 300 K，再跑 15000 步。

| 项目 | 结果 |
|---|---|
| 点火（进入 ±5% 功率带） | 第 **1945 步** |
| 末 1000 步功率误差 / CV | **+0.0046% / 0.0002%** |
| 熄火 / 温度失控 / 发散 | **0 / 0 / 0**，`accept.all=true` |
| 末 1000 步 T_std | 0.544 K |
| 点火瞬态 | 功率峰值 34191 W（过冲 14%）、单步温升 464.9 K、最高温度 11153 K（低于 16000 K 硬限） |
| 电流 | 点火阶段顶到 `I_MAX=30000 A` 饱和 1720 步，之后成功回撤，稳态不饱和 |

结论：**同一套最优配置从纯冷态也能点火并长期稳定在 30kW**，不再只有续算证据。
对照前序 SIMPLE 冷启动 3500 步仅 667 W，Coupled 把点火步数显著缩短。

**仍需留意的长期行为**：冷启动稳态电流约 440 A，续算稳态约 303 A；两者功率都锁在 30000 W、
温度都在 9050 K 附近，但 UDS 场幅值不同（0.0002 vs 0.0003），且末 1000 步电流仍分别
−2.3% / +3% 缓慢漂移。说明系统存在多个准稳态分支、电流在 15000 步尺度上未完全静止；
不影响功率验收，也**不是**周期性熄火或温度抖动。

### 2. 交付包实机核验（不是纸面承诺）

另起一个独立 Fluent 2024 R2 会话，以本目录为工作目录，实读 `E19_30kW_BEST.cas.h5 + .dat.h5`：

- 网格 14602 cells / 3 zones 读取成功；`libudf` 15 个 UDF hook 全部加载（含 `my_adjust`、`energy_Joule` 等）；
- `p_v_coupling = Coupled`、`temperature URF = 0.5`、10 个 report definitions 齐全；
- `P_udm7_W` 实测 **29998.5 W**；连跑 5 步功率 29998.5 → 30003.6 W、温度 9027.5 K 稳定；
- case 设置已固化写回，`control_state.txt` 已还原为与末态 Data 自洽的值；
- `overall_ok = true`，完整报告见 `验证记录/交付包实机核验.json`。

### 3. FluentMCP 交叉核验

MCP `compare_files` 对「原始基准 case」与「本交付 case」做轻量对比：**diff_count = 0**，
即网格 / 区域 / 模型 / 材料 / 边界条件结构完全一致，证明第 3 章冻结项未被改动。
求解器方法差异不在轻量对比范围内，由同会话 `set_state/get_state` 回读证据确认。
