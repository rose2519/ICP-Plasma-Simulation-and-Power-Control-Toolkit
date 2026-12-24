# ICP 科研工作流使用手册

## 平时从哪里进

| 要做的事 | 入口 |
|---|---|
| 了解当前进度和下一计算 | [CURRENT_STATUS](CURRENT_STATUS.md) |
| 查算例、图件、报告或比较剖面 | 双击 [工作台启动器](../dashboard-local/start.cmd)，选「算例数据对比」 |
| 换 Agent 接手 | 授权私库的 agent/START.md |
| 查论文工况与研究笔记 | Obsidian 打开 agent-kb 文件夹，进入 notes/00 研究首页.md |
| 查原件、批注和写作引用 | Zotero 的「ICP 科研」分类和 LIT 编号；8 篇论文与 8 份 PDF 已入库，Word 插件可调起 Zotero |

可复制给新 Agent 的开场语

> 读 ICP 私有知识库的 agent/START.md，再读主仓当前分支的 AGENTS.md 和 docs/CURRENT_STATUS.md。先核实父场、实际文件和可用证据，再接手我指定的任务。

## 仿真顺序

1. 从状态页和专题配方核对模型、工况、父检查点与验收指标。
2. 新运行从 [manifest 模板](../cases/research/manifest.template.json) 建立记录，使用独立编号和 ASCII 目录。旧编号根据原始记录继续查阅。
3. 输入、代码、日志和关键 Case/Data 留在档案目录。数值验收、物理对照和发布各自记录，失败运行保留最后有效检查点及原生报告。
4. 运行 python -I -B -X utf8 dashboard-local/research.py --check --index。工作台直接使用登记的 manifest，CSV 可作为离线总览。
5. 图件归档时记录 Run ID、文献图号、数据与脚本版本、坐标、单位及输出文件。报告和工作台引用同一份证据。详见 [实验记录规范](RUNS.md)。
6. 更新状态页和工作台结论后，按对应仓库的授权范围审查文件与同步。

现在可用 G0AR、S00、S01 练习。选择近轴 40 mm 可看清差异，切换「全部采样」查看外侧。导出的 CSV 包含全径向原始采样点和参考数据列。Yu 2014 实验误差棒按论文图读口径。G0AR 与 S00/S01 的沉积功率分别为 27 与 30 kW，适合判断结果差异。核对入口、模型和选用的论文工况后再解释原因。

## 文献与笔记

Zotero 收录条目并维护真实作者、DOI 和 PDF。Obsidian 主要记理解、疑点和想验证的假设。共享参数卡记录关键量、原文页码、图号及适用工况。正式报告用 Zotero 在 Word 生成引文和参考文献表。

新论文按「原件 → Zotero 元数据与批注 → 必要时建立参数卡 → 关联 Run ID 和图号」处理。一个条目可归入多个分类。使用已有 LIT 编号标记 Zotero 记录，在 Obsidian 用相同编号搜索。无法识别的元数据与图读数以原文核验。个人草稿保存在私库的 notes/local，已配置 Git 忽略。

## 日常备份

主仓和授权私库分别同步经审查的轻量资料。Case/Data、完整日志和论文原件复制到独立备份盘。Zotero 退出后整体备份数据目录；对链接附件同时备份原件目录。新电脑先核验数据并恢复目录，再打开项目、Vault 和 Zotero。操作前的 Zotero 备份见本机 EnvArchive。

## 六个 Codex Skill

新 Codex 会话可以使用下列名称。其他 Agent 从私库 agent/START.md 进入，读取 agent/skills 下同名 SKILL.md，并执行相同命令。

| Skill | 常用任务 |
|---|---|
| $icp-takeover | 核对当前分支、状态与父证据，交接 J0 |
| $icp-fluent | 运行前核查输入和版本，使用算例原配方，监控授权进程 |
| $icp-archive | 创建 Run ID、捕获保存场及 SHA-256、更新工作台索引 |
| $icp-validation | 校验原生收支、检查点及文献剖面对照 |
| $icp-plot | 生成统一 PDF/PNG、外置图注和 provenance |
| $icp-literature | 按 LIT 编号提取参数卡与对照关系 |

## 后台验收与资料位置

- 工作台现有 10 条运行记录、5 组正式图、9 条文献／笔记入口和 39 条历史问题。可按状态、文献或问题类别筛选。已有三组剖面可直接比较。
- S00 已通过输入指纹及 Fluent 2024 R2 安装路径预检。用 S01 历史失败证据在临时目录验证了 v2 建档、检查点捕获、幂等重试和数值筛查。J0 仍待实际启动。
- 两套实验测点可调用 workflow.py compare G0AR --reference Y14 或 --reference F08。分别得到 238.34 K 与 242.30 K，数值各自绑定图号、测点和误差棒。
- Zotero 后台准备保存在 dashboard-local/zotero-import-audit.csv、zotero-setup.js.txt 和 icp-references.csl.json。应用内已核验：「ICP 科研」分类 8 篇条目与 8 份 PDF 全部可定位，Yu 2019 原有的 2 条批注保留，库中原有的 Niu 2021 条目未改动。Word 空白副本验证：Zotero 功能区可调起 Add/Edit Citation 引注检索并选中条目，Add/Edit Bibliography 能写入带 `ZOTERO_BIBL` 域的格式化参考文献表（GB/T 7714）；在无前台交互的自动化 Word 窗口里，引注确认后的 `ZOTERO_ITEM` 域回写未落盘，正式写作前请在正常打开的 Word 窗口里点一次确认。
- Obsidian 已切换到 agent-kb 保险库：notes/ 下 70 篇笔记、137 条可解析内部链接，原生关系图仅显示 notes 路径；内置 Bases 配置文件保留。打开 `notes/00 研究首页.md` 可进入文献卡、研究问题与反链。

## 版本与备份命令

    python -I -B -X utf8 cases/research/git_status.py
    python -I -B -X utf8 cases/research/git_status.py --verify-remote
    python -I -B -X utf8 cases/research/backup.py X:/ExistingBackupFolder/ICP_20261224 --copy
    python -I -B -X utf8 cases/research/backup.py X:/ExistingBackupFolder/ICP_20261224 --verify

X: 是示例，替换为已授权的独立备份盘下的现有父目录。backup 会创建新目录且对每个选定文件回读 SHA-256。文件范围包含关键场、代表性失败现场、图件和论文原件。全量生产档案应按各专项另行备份。完整 Git 历史用 git bundle create <新文件> --all 打包，再用 git bundle verify 校验。bundle 保存提交对象；未提交研究资料另按文件备份。

同步前在对应仓库核对目标分支、变更及文件权限。用 git diff --cached --check 核对已暂存差异，按授权同步指定分支，再用 --verify-remote 比较本地 HEAD 与远端对象。主仓当前发布分支为 `codex/chamber15-single-temperature`，已设置上游并核验远端 HEAD；历史 `main` 分支保持原地未覆盖。私库 `agent-kb` 在 `main` 发布，`.obsidian/` 与 `notes/local/` 不进入仓库。实验原件和本机路径按各自授权范围处理。

本机 EnvArchive 中的 ICP_verified_20261224_162056 含关键场证据和两个验证通过的 Git bundle。Zotero 基线备份同在 EnvArchive，目录名为 Zotero_before_ICP_20261224_160107。
