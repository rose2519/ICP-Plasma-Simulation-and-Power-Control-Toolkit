# 仓库目录结构建议

目标：让"源码 / 算例 / 文档 / 脚本 / 调试记录"五件事各自有家，让外部学习代码与自研成果**物理隔离**，让 20 多个历史编号目录能找到归宿而不用推倒重来。

---

## 一、目标结构

```
ICP-Plasma-Simulation-and-Power-Control-Toolkit/
│
├── README.md
├── LICENSE                       # MIT（代码）；数据另注
├── CITATION.cff                  # 可选：论文/报告引用信息
├── .gitignore
├── .gitattributes
├── CHANGELOG.md                  # 面向使用者的摘要式变更（详细版在 docs/）
│
├── src/                          # ★ 唯一可编译源码区
│   ├── udf/
│   │   ├── main_udf_0_1atm.c              # 当前基线（规范路径，历史靠 tag 取）
│   │   ├── air_property_0_1atm.c          # 物性表：σ/ρ/cp/k/μ(T)
│   │   ├── air_property_0_1atm.README.md  # 数据来源、温区、插值方式、引用
│   │   └── legacy/                        # 仅 1–2 个"分离文件"的历史形态
│   │       └── main_udf_2t_*.c            # 2T 多文件版（core/sources/uds）
│   └── udf_lite/
│       └── main_udf_lite.c                # 336 行精简版
│
├── cases/                        # 算例"配方"，不放 case/data
│   ├── E19_30kW/
│   │   ├── README.md             # 几何、边界、zone/UDM/UDS 编号对照表
│   │   ├── control_config.txt
│   │   └── journal.jou           # 可复现的 TUI 命令序列
│   ├── Yu2019_1.76MHz/
│   ├── 3coil_30kW/
│   └── flow_sweep_0.5-1.8gs/     # 只放参数表与驱动脚本，不放 14 份场数据
│
├── configs/                      # 跨算例复用的参数模板
│   ├── baseline_30kW.conf
│   ├── cold_start.conf
│   └── README.md                 # 每个键的含义与生效条件（含"改了不生效"的坑）
│
├── docs/                         # 给人看的
│   ├── VERSION_HISTORY.md        # 版本变更清单（逐版 diff 级，本仓库核心资产）
│   ├── PHYSICS_MODEL.md          # 方程、假设、σ 闭合等级、适用范围
│   ├── CONTROL_LAW.md            # D3 β 律推导、保护逻辑优先级、参数整定
│   ├── NUMERICS.md               # Coupled/URF/离散/收敛判据/能量审计口径
│   ├── VALIDATION.md             # 文献对标表、误差、不可比项
│   ├── PITFALLS.md               # 踩坑笔记（UDF 编写 / Fluent 运行 / PyFluent）
│   ├── REPRODUCE.md              # 从零复现一份算例的完整步骤
│   └── assets/                   # 仅放文档引用的小图（<500 KB/张）
│
├── scripts/                      # 自动化
│   ├── pyfluent/
│   │   ├── run_case.py           # 启动/连接/迭代/写盘（try-finally 必关会话）
│   │   ├── verify_case.py        # 回读校验：UDF 函数数、UDM7 功率、耦合设置
│   │   └── sweep_flow.py         # 多工况串行队列（单 Fluent 会话）
│   ├── post/
│   │   ├── plot_control.py       # control_log.csv → 曲线
│   │   └── energy_audit.py       # UDM7 vs UDM20 vs 出口焓流
│   └── build/
│       └── build_libudf.ps1      # 显式 MSVC 环境编译（绕过 vcvars 注册表）
│
├── notes/                        # 过程记录：只增不改
│   ├── 2026-09-10_seed_and_lambda.md
│   ├── 2026-11-11_closed_loop_debug.md
│   ├── 2026-11-23_2t_udm_vs_uds.md
│   ├── 2026-12-10_config_inline_root_cause.md
│   └── README.md                 # 索引：日期 / 主题 / 结论一句话
│
├── evidence/                     # 少量"可核对"的证据样本
│   ├── control_log_v0.20_head200.csv
│   ├── control_log_v0.20_tail200.csv
│   └── README.md                 # 说明每组实验的完整数据在哪里（Release 链接）
│
└── external/                     # ⚠️ 第三方代码隔离区
    ├── README.md                 # 名称 / 来源 URL / 许可证 / 用途 / 读了哪部分
    └── .gitkeep                  # 其余内容一律 gitignore
```

---

## 二、每个目录的职责与硬规则

| 目录 | 放什么 | 绝不放什么 | 硬规则 |
|---|---|---|---|
| `src/` | 可编译的 `.c/.h`，一个规范文件名 | 任何 `libudf/`、`*.dll`、算例 | 同一时刻只有一份 `main_udf_0_1atm.c`；历史版本用 tag 取，不铺副本 |
| `cases/` | `control_config.txt`、`journal.jou`、README（几何/zone 对照） | `*.cas.h5`、`*.dat.h5`、`*.msh`、`autosave/` | 算例必须"配方化"：别人拿到 `.msh + 本目录文件` 能重建 |
| `configs/` | 参数模板 + 键说明 | 实验产物 | 每个键注明"何时生效/被谁覆盖"（例如 `BETA_MODE=1` 时 `BETA_HIGH/LOW` 不生效） |
| `docs/` | 稳定文档（会随版本更新） | 一次性草稿 | 文档与代码同 PR 更新，不允许"代码改了文档没改" |
| `scripts/` | 可重复执行的自动化 | 一次性 ad-hoc 脚本 | 脚本必须幂等、必须 `try/finally` 关 Fluent 会话 |
| `notes/` | 调试日记、失败记录、根因分析 | 结论性文档（应升级到 docs） | 文件名 `YYYY-MM-DD_主题.md`；只增不改，修正写新文件 |
| `evidence/` | 截断日志样本、关键截图 | 全量 `control_log.csv`（上万行） | 每组数据 ≤ 400 行；完整数据走 Release |
| `external/` | **只有** `README.md` | 任何第三方源码 | 见第四节 |

---

## 三、从现有目录迁移（不动原数据，只建"入库视图"）

现有 20 多个编号目录**不必重命名或删除**，它们仍然是有价值的现场记录。做法是：新结构从旧目录"取件"，旧目录保留为本地归档（不进 git，或整体忽略）。

| 现有目录 | 去向 | 取什么 |
|---|---|---|
| `00_Original_Backup/`、`01_…base`、`02_…2019`、`03_9.8` | tag `v0.1.0`/`v0.2.0` | 仅 `.c` |
| `04_onlyairchange/`、`05_9.10/` | tag `v0.3.0`–`v0.6.0` | `.c` + 首次引入的物性表 |
| `06_10.1/`、`07_10.13/` | tag `v0.7.0`–`v0.11.0` | `.c`（`07/3` 的配置实验仅记录在 VERSION_HISTORY） |
| `08_11.5/` | tag `v0.12.0`、`v0.13.0` | `.c` |
| `09_Case_E19_30kW/05_Best_Verified/` | tag `v0.15.0` + `cases/E19_30kW/` | `.c`、`control_config.txt`、复现要点 |
| `09_…/ICP_30kW_Best_20261112/验证记录/` | `docs/` + `notes/` | 决策日志 → `notes/2026-11-12_closed_loop_decision.md` |
| `10_NonLTE_Study/04_UDF_Source/` | tag `v0.16.0` + `src/udf/legacy/` | LTE 基线（编码归一）；2T 三文件 |
| `10_NonLTE_Study/11_Logs/ERROR_LOG.md` | `notes/2026-11-23_2t_error_log.md` | 全文（E01–E21 是最有价值的调试档案） |
| `11_LTE_Power_Scaling/`、`12_Case_Yu2019_Align/` | tag `v0.17.0` + `cases/Yu2019_1.76MHz/` | `.c`、参数、对标表 |
| `13_Mesh_Capability_Test/` | `docs/NUMERICS.md` 一节 + `notes/` | 能力边界结论（改 msh 可行、mesh/scale 不可用） |
| `14_LTE_Literature_Validation/` | `docs/VALIDATION.md` | 误差表（Tmax +6.3%、速度 −45%、qJ 峰 −74%） |
| `15_2T_Autonomous_Development/` | `notes/2t_/` + `src/udf/legacy/` | 审计报告、Gate A 报告、M1 三文件 |
| `16_Fluent3Coil_E19Rerun/` | tag `v0.19.0` + `cases/3coil_30kW/` | `udf_src_lite`、网格统计、流率结论 |
| `17_JAXA_110kW/` | tag `v0.18.0` | `.c` + "失败原因"写入 VERSION_HISTORY |
| `18_Project_Review_20261205/` | `docs/` | 只读核查结论（docx 不入库，转 md 摘要） |
| `19_case_back/` | tag `v0.20.0`/`v0.21.0` + `cases/flow_sweep_/` | `.c`、`control_config.txt`、`MODIFICATION_REPORT.md`→`notes/` |
| `mcp_deploy/`、`mcp_servers/` | **不入本仓库** | 与 ICP 仿真无关的工具链，另建仓库 |
| `UDF_Fluent_踩坑笔记_20261111.md` | `docs/PITFALLS.md` | 全文 |
| `*.rar`、`*.pdf`、`90kW仿真参考数据.pdf` | Release 附件 / 网盘 | 不入 git |

---

## 四、外部学习代码的隔离（重点）

你今天的第三方 ICP 代码**不应该出现在这个仓库里**，理由有三：许可证可能不兼容、会污染 `git blame`、会让"哪些是我写的"说不清。

推荐做法（三选一，按严格程度排序）：

**① 完全分离（推荐）**
放仓库外的独立目录，例如 `D:\Research\90_External_ICP_Refs\`，自己的仓库里只在 `external/README.md` 写：

```markdown
# 第三方参考资料（不随本仓库分发）

| 名称 | 来源 | 许可证 | 用途 | 读后结论 |
|---|---|---|---|---|
| <repo-name> | https://github.com/xxx/yyy | MIT | 对照磁矢势离散方式 | 其采用 A-φ 混合格式，与本项目 U-θ 一致，可借鉴其 σ 表插值 |
```

**② 同级独立仓库 + README 互链**
自己建 `icp-external-refs`（private），在本仓库 README 里给链接。优点：可留 commit 记录；缺点：多一个仓库要维护。

**③ submodule（不推荐用于学习用途）**
`git submodule add <url> external/<name>`。会把第三方 commit 钉进你的仓库，clone 时必须 `--recursive`，且许可证边界依然模糊。

**无论哪种，都不要做的事**：改个文件名当自己的、把对方 `.c` 拷进 `src/`、把对方算例 `.msh` 当自己的基准网格。

---

## 五、命名规范

| 对象 | 规范 | 反例 |
|---|---|---|
| 版本 tag | `vMAJOR.MINOR.PATCH`，历史调试版 `v0.x.0` | `final2`、`新版`、`0910` |
| UDF 规范文件 | `main_udf_0_1atm.c`（压力写在名字里） | `main_udf_0_1atm_ASCII_backup_20261013_155502.c` |
| 算例目录 | `<来源/文献>_<功率>kW[_<频率>]`，全 ASCII | `新建文件夹`、`5_last`、`case_back` |
| 配置模板 | `<工况>_<用途>.conf` | `control_config - 副本.txt` |
| 调试笔记 | `YYYY-MM-DD_主题.md` | `笔记.md`、`tmp.md` |
| 日志样本 | `<版本>_<指标>_<head|tail>.csv` | `control_log(1).csv` |
| 脚本 | 动词开头：`run_ / verify_ / plot_ / sweep_ / build_` | `a.py`、`test2.py` |

**硬性要求**：算例与工作目录**禁止中文**（Fluent 会报 `File not found`，实测踩过）。

---

## 六、什么进 git，什么不进

| 类型 | 进 git | 去哪 |
|---|---|---|
| `.c` / `.h` / `.py` / `.jou` / `.md` / `.conf` / `.csv`(小) | ✅ | `src/` `scripts/` `docs/` `configs/` `evidence/` |
| `*.msh`（<5 MB，且是关键基准） | ⚠️ 可选 | `cases/<name>/mesh/`，或走 Git LFS |
| `*.cas.h5` / `*.dat.h5` / `autosave/` | ❌ | Release 附件 |
| `libudf/` / `*.dll` / `*.trn` / `*.log` | ❌ | 本地 |
| `*.pdf` / `*.rar` / `*.docx` | ❌ | Release / 网盘 |
| `control_log.csv` 全量 | ❌ | 只存 head/tail 样本到 `evidence/` |
| 第三方源码 | ❌ | `external/README.md` 索引 |

体积红线：**仓库 < 50 MB，单文件 < 5 MB**。越过就说明放置策略错了。

---

## 七、可选增强（按性价比排序）

1. **`cases/*/README.md` 里放 zone/UDM/UDS 编号对照表**——本项目最容易出错的地方就是 zone 23 vs 12、UDM 数 23 vs 30，一张表能省几小时。
2. **`configs/README.md` 写明"哪些键改了不生效"**——`BETA_MODE=1` 时 `BETA_HIGH/LOW` 无效、`MAX_DOWN_RATE` 会被 `MAX_RATE` 钳回去，这类坑只有踩过的人知道。
3. **`docs/REPRODUCE.md` 固化"四步复现"**：放两个 `.c` → 不复制 `libudf` → Coupled + 能量 URF 0.5 → 看 `control_log.csv` 的 `P_plasma_W`。任何一步偏差都会导致结论不可比。
4. **GitHub Actions 只做轻量校验**（`c` 语法不编译 Fluent，可用 `gcc -fsyntax-only` 配假 `udf.h` 桩；或只做 markdown lint + 文件体积检查）。不要试图在 CI 里跑 Fluent。
5. **`CITATION.cff`**：如果这套东西要进论文或组会汇报，写上作者、年份、版本，方便他人引用具体 tag。
6. **`CHANGELOG.md` 用 Keep a Changelog 格式**，条目链接到 `docs/VERSION_HISTORY.md` 的对应小节，避免两处维护。
