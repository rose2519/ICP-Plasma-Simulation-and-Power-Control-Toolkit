# v1 最终研究：两种模型、六套本地场包

完整报告已发布：[最终图文报告](../../docs/V1_FINAL_REPORT.html) · [134页PDF](../../docs/V1_FINAL_REPORT.pdf)，含131幅独立图。本机入口为 `v1/START_HERE.html`。执行与限制见 [研究记录](../../docs/V1_FINAL_CAMPAIGN.md)，当前结论以唯一状态页为准。

## 明确区分热源

- **Q01 指定源**：空气、10 kPa、300 K、0.0018 kg/s、27 kW，层流、固定压强LTE物性、论文壁温近似。51–84 mm 内轴向近似均匀、径向线性衰减的体热源；不求解RF反馈，电流/洛伦兹力为零是模型定义。Yu 2014 本身也采用热源模型。
- **C90 全截面电磁对照**：从 v1.3.0 热场出发，只改变入口，保留原物性、30 kW、1.76 MHz、standard k–ε 与原壁面设置。由温度/电导率解复矢势、焦耳热与洛伦兹力，电流为峰值相量。数值稳定不消除原物性身份、插值与输运适用性的限制。

用户于2026-12-21转述老师认可左侧全截面平均进气；本轮采用此工程近似，但不冒称已经解析真实带角度窄缝的三维动量结构。Q01与原C90的差别不止入口；直接入口对照只使662 mm近轴温度提高约16.2 K，不能把Q01的全部改善归因于进气。

## 本地交付入口

| 文件夹 `v1/FINAL/…` | 文件名前缀 | 用途 |
|---|---|---|
| `01_Q01_Prescribed_Stable` | `Q01_Prescribed_Coarse` | 指定源原网格正式热态基准，G0AR同源重启 |
| `02_C90_FullInlet_EM_Stable` | `C90_FullInlet_EM` | 正常电磁对照，C90FullR同源重启与恒流测试 |
| `03_Q01_Medium_Grid` | `Q01_Prescribed_Medium` | 中网格研究，按包内验收状态使用 |
| `04_Q01_Fine_Grid` | `Q01_Prescribed_Fine` | 细网格研究，按包内验收状态使用 |
| `05_Paper_90kW_2gs` | `Paper90_2gs` | 2.0 g/s、27 kW，Yu 2014图13/14工况 |
| `06_Paper_70kW_2gs` | `Paper70_2gs` | 2.0 g/s、21 kW，Yu 2014图13/14工况 |

每包包含同名前缀的 cas.h5/dat.h5、`main_udf.c`、`air_property_0_1atm.c`、原生收支、迭代记录和交付哈希清单。不含libudf。大场与网格仅本地保留，不在Git中；克隆仓库缺少输入时须按 `manifest.json` 报告具体文件名及SHA256，禁止换成E19、裸网格或历史同名场。

## 独立复算

在项目根目录运行。需要已配置的 Fluent 2024 R2 许可证、Python 3.10 与 ansys-fluent-core；可通过 `--fluent` 指定242可执行文件。

```powershell
python -B cases/V1Final/run.py prescribed v1/FINAL/01_Q01_Prescribed_Stable/Q01_Prescribed_Coarse ContinueQ01
python -B cases/V1Final/run.py em v1/FINAL/02_C90_FullInlet_EM_Stable/C90_FullInlet_EM ContinueEM
```

脚本先核对两份输入与两份规范源码SHA256，只在新的ASCII试验目录运行；2D、Double Precision、1个计算进程；不初始化、不启用两条UDS输运。入口两区合计必须回读0.0018 kg/s，实际通量逐段核验。每1000步保存成对场及原生质量/能量报告，出现STOP、CSV停更或热场异常立即保留现场并退出。`--steps` 至少5000；达到步数不自动等于收敛。

手工使用Fluent时复制同包两份场与两份C至全新ASCII目录，Read Case & Data后自动编译。指定源不适用固定电流测试。旧D3/control_state流程不适用。不要复制历史编译目录，不原地覆盖交付场。

读取后先迭代20步，让本次会话的UDF状态建立，再核对P7/P20、实际入口、温度和原生收支。读取后尚未执行adjust时，UDM仍有保存值，但原生User Energy Source可能暂为0，不能用这个初始化前报告作稳态收支。指定源期望电流列为0（未求解电流），电磁组应接近503.33 A峰值；两者实际热功率分别约27/30 kW。

## 核验与证据

数值初筛、完整检查点/重启剖面差、文献五点与误差棒、局部加密、RF冻结电导率细化、残差、源积分和异常均见报告。细化网格出现非活跃父单元区21/22，不能把文件总单元数当有效流体单元数。RF冻结网格细化不是流动重耦合或网格无关证明。

LTE电磁诊断EM01/EM02/EM03/EFullLTE未作为正式稳定交付；保留源码与大场在本机实验区，Git记录参数、哈希、日志摘要和证据，不将试稿冒充规范源。

分析脚本和数字化参考数据按原路径映射归档在 `analysis_snapshot`，`restore_report_tools.py` 只补齐缺失文件；遇到现有文件哈希不同会保留原件并报错。恢复后，在具有完整本地场证据树的机器上运行 `v1/experiments/V1Final/build_report.py`、`organize_report_assets.py`、`print_report.py` 可重建报告。仅有Git克隆仍缺二进制场；分析快照与原始CSV保留原字节，以便哈希核对。
