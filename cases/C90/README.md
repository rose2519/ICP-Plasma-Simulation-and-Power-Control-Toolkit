# C90 后腔体热态续算

**目标**　单温空气、10 kPa、1.76 MHz、名义 90 kW，采用 1/3 沉积效率，求解域目标 30 kW。入口 1.8 g/s 即 0.0018 kg/s。线圈电流按峰值相量定义。适用 Fluent 2024 R2、2ddp、一个计算进程。

## 直接用 Fluent

1. 从本机 `v1/1.3/C90_18/` 复制 `C90_18.cas.h5`、`C90_18.dat.h5`、`main_udf.c`、`air_property_0_1atm.c` 到新建的全 ASCII 工作目录。与 [指纹清单](manifest.json) 核对。不带 libudf。
2. Fluent Launcher 工作目录选新目录。选 2D、Double Precision、1 个 Solver Process。File → Read → Case & Data，选 `C90_18.cas.h5`，确认同名数据一起读入。让 Fluent 在新目录自动编译。两份 C 文件都是无 BOM 的 ASCII。加载失败时停止，先排除旧库和路径。
3. 含后腔体，单元数 12,222。核对下表、压力及 UDS。读入场的 Tmax 约 10,364 K。**不要初始化、不要 patch、不要打开 UDS 输运、不要添加额外热源**。不读 `control_state.txt` 或 `icp_params.txt`。求解器沿用稳态、轴对称带旋流选项，来流无预设旋流，Coupled，能量欠松弛 0.5，动量与温度二阶迎风，k、ε 一阶迎风。残差监控打开，固定步数验证时关自动停机。
4. 先算 20 步，在新目录检查 `c90.csv`。局部 step 从 1 重计，Fluent 的全局迭代数沿用存盘值。I 应接近 531 A，P20 接近 30,000 W，实测入口 0.0018 kg/s。确认后再继续，另存 case 和 data。回流警告在当前构型存在，检查净通量和热流，勿用禁止回流掩盖。
5. 出现 `[C90] STOP`、CSV 停更、入口错误或温度不符立即停止。UDF 会标记故障并停止更新，源函数随后返回零，**不能保证 Fluent 自行停止**。用干净的进程恢复，禁止在含旧全局状态的会话直接切换算例。旧 UDM 名称可能随模版保留，以下标含义为准。

| ID | 核对项 |
|---:|---|
| 10 | 97 个线圈固体单元，三匝中心约 x=51、67.5、84 mm，r≈51 mm |
| 11 | 外围绝缘域 3,664 个固体单元，10 和 11 区温度固定 300 K |
| 12 | zone_plasma 流体 8,461 单元。x 动量 `z_potential_Vector`，径向动量 `r_potential_Vector`，能量 `energy_Joule` |
| 13、14、15 | 轴线、压力出口 10,000 Pa（操作压力 0）、质量入口 300 K。出口回流温度 300 K |
| 18、19 | 与 12 区相邻的流体侧壁面。核算流体能量时只取流体一侧 |

调整钩子 `my_adjust::libudf`。2 UDS 在三区存储 A 的实、虚部，两个输运方程均关闭。兼容旧挂接的六个 UDS 源返回 0。23 UDM 分配给三区。0 为 σ，1–4 是两相量各自 x、r 导数，5 为峰值电流，6 为 |A|²，7 为原始焦耳热，8、9 为径向、轴向力，10、11 为 A/r² 分量，12–19 是 E、J、Bz、Br 复分量，20 为实际热源，21–22 预留。源只在流体区返回。工程中 `Umax_ms` 是最大正轴向速度，`xq_mm/rq_mm` 是热源峰值位置，`Hout_pos_W` 仅为出流侧近似焓通量。能量以原生报告为准。

## 脚本复查

从项目根目录运行。实例使用本机 Python 3.10、ansys-fluent-core 0.43.1、h5py 和 numpy。额外电磁复核需要 scipy。使用已配置的 Ansys 安装。下面的可选 PYTHONPATH 适用于本机已有的依赖目录。每次更换未占用的输出目录名。

```powershell
$env:PYTHONPATH = (Resolve-Path v1/experiments/C90/deps).Path
$env:PYFLUENT_FLUENT_ROOT = 'D:\Program Files\ANSYS Inc242\v242_plain\fluent'
python -B cases/C90/audit.py v1/1.3/C90_18/C90_18
python -B cases/C90/check_em.py v1/1.3/C90_18/C90_18
python -B cases/C90/run.py v1/1.3/C90_18/C90_18 v1/experiments/C90/recheck_01 --restart 500
python -B cases/C90/run.py v1/1.3/C90_18/C90_18 v1/experiments/C90/hold_02 --restart 80 --hold
```

`--hold` 先执行指定续算步数，然后锁定电流 400 步，再控功率 400 步。锁定状态只在会话内有效。脚本通过带双引号的 journal 调用 `icp_hold_current::libudf` 与 `icp_resume::libudf`。对比 `fixed` 列的 0 → 1 → 0。脚本输出 `balance.txt`，第二份热流报告为流体单侧口径。

## 从历史 C 热场重放

```powershell
python -B cases/C90/run.py v1/v1.1.1/inputs/128_chamber_0.8gs_final v1/experiments/C90/ramp_02
```

脚本先校验输入哈希，在副本中仅改写 UDF 编译源路径，读取原热场后关闭两个 UDS 输运。依次设 0.0005、0.0008、0.0012、0.0015、0.0018 kg/s，分别 1200、500、500、500、3200 步。原试算手动分段控制，额外在 400 和 4900 步保存过检查点。脚本按小段审查 CSV，采用相同工况和总步数。原始 C 场来自历史版本，首步继承 UDM20。禁止换成同名未修正模板。`audit.py` 检查最终热态，过渡过程允许限幅导致 P20 暂时偏离。

Git 克隆不含二进制，也不自动安装 Fluent、许可证或 Python 依赖。更多背景见[试验报告](../../docs/C90_REPORT.md)。

## 复查图片

在空白输出目录用 Python 运行本目录的脚本。`fields.py` 和 `profiles.py` 的唯一参数是交付文件的绝对路径前缀，去掉 `.cas.h5`。`traces.py` 无需参数，直接读取 Git 的 evidence 采样数据。报告原图使用完整日志。输出保存在当前目录，需要 matplotlib 和微软雅黑或替换同类中文字体。profiles 会同时写出 profiles.csv。不要在旧证据目录直接运行。
