# AGENTS.md · 接手前必读

> 本文件给**接手的 Agent 或新同事**看。人类读者可以从 `README.md` 开始。
> 最后更新：2026-12-11

---

## 1. 这个项目是什么

Ansys Fluent + UDF 做的 **2D 轴对称感应耦合等离子体（ICP）**仿真，外加一套**闭环功率控制**。

- 模型：单温 LTE，双 UDS（磁矢势实部/虚部），21 个 UDM
- 闭环：D3 自适应 β 律调线圈电流，把沉积功率锁到 30 kW（误差 <0.01%）
- 状态：`v0.x` 是**带已知缺陷的历史调试版存档**，`v1.x` 才开始修正

**别把它当成一个能直接用的求解器。** 已知物理缺陷（σ 冷态打底、缺辐射、单温 LTE 系统性偏高）写在 `docs/VERSION_HISTORY.md` 第 2 节。

---

## 2. 三条铁律

| 铁律 | 原因 |
|---|---|
| **`v0/` 只读**，不改、不删、不在里面跑新算例 | 那是 3.7 GB 的原始现场，改了就再也对不上日志 |
| **`src/` 只放已验证的版本**，过程稿留在 `v1/` | `src/udf/main_udf.c` 是唯一规范文件，tag 指着它 |
| **`v1/reference/` 的第三方源码不许拷进 `src/`** | 许可证 + 代码归属；引用思路要在注释里写出处 |

另外：**算例工作目录必须全 ASCII 路径**（中文路径会让 Fluent 报 `File not found`）。

---

## 3. 目录地图（先分清"哪些在 git 里"）

```
01_Fluent_ICP_Project\
├── README.md            ← 项目主页（GitHub 首页，给人看）
├── AGENTS.md            ← 本文件（给 Agent 看）
├── .gitignore .gitattributes
│
├── src/                 ★ 在 git 里 —— 唯一可编译源码
│   ├── udf/main_udf.c           规范文件（= v0.20，1012 行）
│   ├── udf/air_property_0_1atm.c  物性表 298 点，300–30000 K
│   └── udf_lite/main_udf_lite.c   336 行精简版
├── docs/                ★ 在 git 里 —— VERSION_HISTORY / PITFALLS / REPO_LAYOUT / EXTERNAL_UDF_REVIEW
├── configs/             ★ 在 git 里 —— control_config.txt 模板（已固化进源码，仅作参考）
├── cases/               ★ 在 git 里 —— 算例配方（不放 .cas/.dat/.msh）
├── external/            ★ 在 git 里 —— 只有 README，记录第三方来源，不含源码
│
├── v0/                  ✗ 只在本地 —— 21 个历史现场目录，约 3.7 GB
├── v1/                  ✗ 只在本地 —— v1.x 工作台：reference/（3 个外部项目）+ 未定稿算例
└── _misc/               ✗ 只在本地 —— 旧笔记原件、上仓准备包、MCP 工具链
```

**从 GitHub clone 只会拿到上面标 ★ 的部分**（13 个文件）。`v0/`、`v1/`、`_misc/` 是作者本机独有的，clone 下来不存在，不要去找。

每个本地目录里都有各自的 `README.md` 说明用途，进目录先看它。

---

## 4. 版本怎么找（重点）

历史共 **22 个 commit、22 个 tag**：`v0.1.0` … `v0.21.0`，再加一个 `v0.21.1-docs`。

```powershell
git tag -l                                  # 列出全部版本
git log --oneline --decorate                # 时间线
git show v0.15.0:src/udf/main_udf.c         # 取某一版的完整代码
git log -p -- src/udf/main_udf.c            # 看这个文件的逐版演进（19 次改动）
git diff v0.14.0 v0.15.0 -- src/udf/main_udf.c   # 两版之间到底改了什么
```

**不要**在 `v0/` 里翻代码副本——那里存的是"当时的现场"（算例、日志、场数据），代码用 tag 取。
对应关系：`v0/README.md` 有目录 ↔ 版本对照表；`docs/VERSION_HISTORY.md` 有逐版改动、缺陷登记、调试结论。

---

## 5. 想知道"最近改了什么"

```powershell
git log --oneline -10                       # 最近 10 次提交
git show --stat HEAD                        # 最后一次提交动了哪些文件
git status                                  # 有没有未提交的改动
git log --oneline origin/main..HEAD         # 本地比远端多出来的提交
```

远端：`https://github.com/rose2519/ICP-Plasma-Simulation-and-Power-Control-Toolkit`（**Private**，需要 rose2519 账号授权）

**提交规范**（沿用已有风格）：

```
feat(vX.Y): 新增什么          fix(vX.Y): 修了什么bug
refactor(vX.Y): 结构重排      docs: 文档    chore: 杂务
```

每次形成稳定版本都要 `git tag -a vX.Y.0 -m "..."` 并 `git push origin --tags`。

---

## 6. 改代码的标准流程

```
1. 在 v1\experiments\<工况>\ 里建算例、跑、调          ← 不进 git
2. 验证通过 → 覆盖到 src\udf\main_udf.c               ← 唯一出口
3. 同步更新 docs\VERSION_HISTORY.md（改了什么/为什么/遗留什么）
4. git add -A → git commit → git tag → git push
```

**第 3 步不能省。** 这个仓库的核心资产不是代码，是"每一版为什么这么改、改坏了怎么发现"的记录。

---

## 7. 跑起来需要什么

- Fluent 2024 R2（或更新），**2ddp（双精度 2D）**
- MSVC（VS 2022）+ Windows SDK；不要复制 `libudf/`，让 Fluent 读 case 时自动编译
- UDM ≥ 21，UDS = 2
- **压力-速度耦合：Coupled**（SIMPLE 在同控制器下达不到验收线，这是全项目最关键的一个数值设置）
- 能量方程欠松弛 **0.5**
- `control_state.txt`：冷启动写 `350 300 0`，续算写上一时刻 `I T P`

细节见 `README.md` 的「快速开始」和 `docs/PITFALLS.md`。

---

## 8. 三个最容易踩的坑

1. **复制 `libudf/`** → 报错或静默用旧 DLL。别复制，让它现编。
2. **配置静默失效**。v0.20 起 `control_config.txt` 已固化进源码（`load_control_config()` 是空函数）。改参数要改源码里的静态默认值，改 txt 没用——**判断依据：多组参数跑出完全相同的结果，就是没生效**。
3. **删掉 `Q_GROWTH`**（热源单步增幅限制 1.12）→ Tmax 直接冲到 25000 K。它是必要数值手段，不是可选项。

---

## 9. 待办（按性价比）

完整清单见 `v1/README.md` 和 `docs/EXTERNAL_UDF_REVIEW.md` 第 3 节。最优先三条：

- [ ] 功率积分 `begin_c_loop` → `begin_c_loop_int`（并行 ghost 单元重复计数，会让 30 kW 读数偏高）
- [ ] 加 `n_uds`/`n_udm` 启动自检
- [ ] 21 个数字 UDM 改 `enum`

**验收线**：改完 30 kW 基线重跑 3000 步，`P / Tmax / I` 与 v0.20 偏差 <0.5%。
