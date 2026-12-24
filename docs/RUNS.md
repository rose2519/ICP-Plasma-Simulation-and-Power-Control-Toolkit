# 仿真归档与图件复用

v2 从实际独立运行开始登记。以 cases/research/manifest.template.json 为起点，在现有命名规则允许的 ASCII 工作目录放置 manifest.json。目录可使用 v2/experiments/J0/R001，Run ID 为 V2-J0-R001。失败和重启各自保留记录及父检查点。开始时写目的、输入和实际代码指纹，收尾时填实际工况、步段、检查点、验收与证据。交付前确认 CASE/DATA 文件成对、实际源哈希、质量与能量报告和复算记录。给出的工况字段用 SI 单位，面板功率与沉积功率单独记录。

运行物、数值验收、物理对照和发布分别登记。数值验收按算例预先给定条件执行。Raw 保存实际 Case/Data、日志和停算现场，CSV 保存抽取结果，正式图保存脚本、数据源和图注。新图优先复用 v1/Closeout20261223/plot.py 的科研配色与输出约定。

在仓库根运行 python -I -B dashboard-local/research.py --check 核验索引。需要 CSV 时加 --index；CSV 初始从 manifest 计算。网站运行时实时读 manifest 与图件索引。旧场使用 cases/research/legacy 的旁挂档案。字段未知时留空，核验后补证。发布版另查主仓规则。

## 从终端完成一条记录

从主仓根运行。以下以 v2 的 J0 独立运行命名为例。开始前核对项目规则、父场及本次实际配方。

    python -I -B -X utf8 cases/research/workflow.py init J0 R001 --title "N-220 cold-flow"

将工况、求解器设置、父检查点和实际版本填入运行目录的 manifest。使用项目已有启动配方。求解结束并保存场后，指定实际存在的保存场 stem。

    python -I -B -X utf8 cases/research/workflow.py inspect v2/experiments/J0/R001 step5000
    python -I -B -X utf8 cases/research/workflow.py capture v2/experiments/J0/R001 step5000 --state 已结束
    python -I -B -X utf8 dashboard-local/research.py --check --index

capture 写入检查点回执，回读实际入口与出口压力，并区分同一步的监控值和日志末行。发生异常时改用「异常停止」或「中止」。同名原生收支记录若数值冲突，先核原始日志与报告，再用 --balance-timestamp 指明证据。归档完成后网页读取更新后的 manifest。

数值检查使用 workflow.py validate --help 查看参数。阈值以该算例的验收条件为准。此命令核查指定检查点的原生质量与热量差、沉积功率及日志入口流率，收敛性、重启复算和物理吻合分别以对应证据判断。缺值返回 missing。

## 渲染与溯源

    python -I -B -X utf8 cases/research/plot_profiles.py dashboard-local/exports/my_662mm G0AR S00 S01 --section 662 --reference --radius 40

输出 PNG、矢量 PDF、外置图注和 provenance.json。绘图需要 Matplotlib。云图继续使用同批保存场的提取脚本。

提取脚本可在运行目录生成 data/profile-index.json，由 capture 登记和校验 CSV。该文件是描述对象的数组。每项包含 path（相对运行目录的 CSV 路径）、quantity、coordinate、section_mm、x 与 y（列名）、units（横纵轴单位数组）。例如 path 为 data/radial662.csv，quantity 为温度，coordinate 为「径向 r，自对称轴」，section_mm 为 662，x 为 r_mm，y 为 T_K，units 为 mm、K。更新数据应另存检查点及其提取索引，避免让旧来源悄悄变化。
