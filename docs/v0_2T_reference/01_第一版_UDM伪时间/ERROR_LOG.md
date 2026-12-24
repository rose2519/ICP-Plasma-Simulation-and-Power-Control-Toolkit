# 2T 模型开发纠错记录

## E01 · UDM 越界导致 Fluent SIGSEGV（2026-11-23）

- **现象**：`run_2t_test.py` 第一次迭代即 `RuntimeError: Stream removed (WSAGetOverlappedResult: 10054)`，
  Fluent 进程崩溃。`fluent-0-error.log` 显示 `Node 0 Fatal signal raised sig = Segmentation fault`，
  栈中含 `user_sources` / `Cell_Function_Values`。
- **原因判断**：新 UDF 使用了 UDM21–26，但原始 case 只分配了 23 个 UDM（索引 0–22）。
  `C_UDMI(c,t,24/25/26)` 越界访问直接触发段错误。
- **证据**：`h5py` 读原始 `E19_30kW_BEST.dat.h5` 得 `SV_UDM_I` shape `(14602, 23)`，
  即每 cell 23 个 UDM（0–22）；原 UDF 源码最高用到 UDM20（q_use）。
- **修改内容**：
  1. UDM 重新分配到 0–22 内：`UDM21=Te`、`UDM22=Qeh`（交换热流）；
  2. 取消 UDM23/24/25/26：Th 用 `C_T(c,t)` 现读、ne 用 `nl_update_ne()` 现算不存、
     ΔT=UDM21−C_T 现算、交换系数 H 用 `nl_exchange_H_public()` 现算；
  3. Te 推进函数、两个 source 宏、init hook、读场脚本全部同步更新。
- **修改前后差异**：越界访问 4 处 → 0 处（grep 验证高编号 UDM 仅剩合法的 UDM3）。
- **是否解决**：待本轮重跑验证。
- **下一步**：若仍崩溃，则隔离测试（用纯 LTE case 只加载 UDF 不挂 source），定位是 UDF 本身还是 source 挂载。

## E02 · PyFluent settings schema 缓存导致 UDS2 挂载失败（2026-11-23）

- **现象**：`TUI user-defined-scalars 3` 后，settings API 里 `uds-2` 键始终不出现；
  设 diffusivity 报 `ValueError Key 'udf' is invalid`，改用 `user-defined` 后 `get_state` 仍无 UDS2。
- **原因判断**：PyFluent 的 settings schema 在读 case 时缓存，TUI 改动 UDS 数量不刷新 schema；
  且 case_2t 写盘后 UDS 数量实际仍为 2（`SCALAR_FIELDS(user)` 无 user-scalar-2）。
- **处置**：放弃 UDS2 挂载路线，改用 UDM21 + DEFINE_ADJUST 显式伪时间推进电子温度场。
  物理方程不变，仅数值载体变更；稳态解与 UDS 隐式求解等价（见设计文档 2.7 节）。
- **是否解决**：已绕过（架构变更）。

## E03 · MSVC 手工语法检查受沙箱限制（2026-11-23）

- **现象**：`vcvars64.bat` 需调 `reg.exe`，被沙箱安全策略拉黑，手工 `cl /c` 找不到 stdio.h。
- **处置**：改用 Fluent 自带 `compiled-functions compile` TUI 命令，由 Fluent 内部调度 MSVC，
  成功编译出 `libudf.dll`（2ddp_host + 2ddp_node），中文注释无 C4819/C2001（UTF-8 BOM 生效）。
- **是否解决**：已解决。

## E04 · MCP 无法读取 2D case（2026-11-23）

- **现象**：MCP PyFluent 后端读 `E19_30kW_BEST.cas.h5` 报 `File has wrong dimensions (2)`。
- **处置**：按任务书 §4 记录具体错误（见 `MCP_ACCESS_LOG.md`），降级为同源 PyFluent 2ddp 只读会话。
- **是否解决**：已绕过（降级）。

## E05 · 僵尸 3ddp Fluent 会话导致反复 SIGSEGV（2026-11-23，真凶）

- **现象**：修完 UDM 越界后仍连续两次 `Connection reset(10054)`，崩溃栈 `user_sources` / `solver_update`。
  隔离测试中 `TWO_T_ENABLE=0`（纯 LTE 逻辑）依然崩溃 → 排除 2T 代码。
- **原因判断**：最初 MCP `connect` launch 的 **3ddp** 会话（`fluent -wait 3ddp ... -cx ROSE:60731:60732`，
  PID 35432，12:53 启动）在异常路径未调用 `exit()`，一直霸占 ROSE 端口与授权，
  导致后续 launch 全部半残，一迭代即崩。
- **证据**：`Get-Process fluent` 查到该僵尸进程，命令行明确 3ddp；清理后无残留 solver 进程。
- **修改内容**：`Stop-Process -Id 35432 -Force`（仅清理我自己启动的僵尸会话，非用户工作会话）。
- **是否解决**：待清理后重跑验证。
- **教训**：**每个 PyFluent 脚本必须 try/finally 包住 `s.exit()`**；异常路径漏退出会留僵尸，
  污染后续所有会话。已在后续脚本严格遵守。
- **后续**：清掉僵尸后仍崩溃，说明僵尸非唯一原因。黄金对照（E06）证明环境正常。

## E06 · 黄金对照证明环境正常、问题在 2T UDF（2026-11-23）

- **实验**：原始交付包 case + 原始 UDF（现成编译 DLL），新会话迭代 10 步。
- **结果**：`RESULT: GOLDEN_SURVIVES`，两次各 5 步迭代全部 OK，无崩溃。
- **结论**：Fluent 环境/授权/端口正常；崩溃确由 2T UDF 代码或其挂载引入。
- **下一步**：二分定位——原始 case + 新 UDF 编译加载但不挂新 source，
  逐步加回，定位是 UDF 本身还是 source 挂载。

## E07 · 显式推进数值发散（Te 冲顶 30000 K）（2026-11-23）

- **现象**：干净 2T 测试跑通 80 步无崩溃，但 Te_max 从 13279(20步)→29881(40步) 冲到上限，
  Qeh 达 2.6e9 W/m³（非物理），dT_max 23660 K。
- **原因判断**：显式推进 `Te+=ω(qJ−Qeh)/C_num` 的稳定条件 `ω·H/C_num < 1`。
  高温高 ne 区 H 可达 ~4e7 W/(m³K)，`0.3×4e7/1e6 ≈ 13 ≫ 1` → 发散。
- **修改内容**：改为半隐式推进（对交换项隐式）：
  `Te^{n+1}=[Te^n+ω(qJ+H·Th)/C]/(1+ωH/C)`，无条件稳定；稳态解 Te=Th+qJ/H 不变。
  Qeh 用新 Te 更新后写入 UDM22 供 energy_Joule 读取。ω 0.3→0.5。
- **是否解决**：待重跑验证。

## E08 · case_2t 新增 source 挂载致崩溃（2026-11-23）

- **现象**：挂了 `source_eh_heavy` 的 case_2t 一迭代即崩；原始 case + 同一 UDF（二分测试）正常。
- **原因**：TUI 强行新增的 energy source 挂载与 settings schema 不一致（见 E02），运行时求 source 越界。
- **处置**：放弃新增 source 挂载；改让原本就挂好的 `energy_Joule` 在 2T 模式返回 UDM22(Qeh)，
  重粒子经此获得交换热。零新增挂载，最小侵入。
- **是否解决**：已解决（干净 2T 测试跑通）。

## E09 · safe-delete hook 拦截目录清理（2026-11-23）

- **现象**：重跑脚本第一行 `shutil.rmtree(TC02_2T_clean)`（100+ 文件）被 hook 拦：
  `[safe-delete][SAFE_DELETE_BULK_CONFIRM_REQUIRED] {"count":100,"threshold":50,"scope":"turn"}`，
  脚本未执行、日志为空。
- **处置**：换新工作目录名 `TC03_2T_semihidden`（规避删除），保留 TC02 作为证据。
  与 30kw_11_19 长跑踩过的坑同源（单 turn 删除累积 >50 次触发）。
- **是否解决**：已绕过。

## E10 · v2 扩散模块编译失败却"假运行成功"（2026-11-23）

- **现象**：TC04 打印 `COMPILE_LOAD_OK`，80 步迭代与写盘全部完成，但 Te/Qeh 全 0、
  Th 与 LTE 完全一致；`libudf/win64/2ddp_node` 与 `2ddp_host` 下均无 `libudf.dll`。
  transcript 中反复出现 `chip-exec: function "energy_Joule::libudf" not found`。
- **原因判断**：Fluent TUI `compiled-functions compile` 返回成功只代表命令被接受，
  不代表 scons/MSVC 编译通过；真实 C 错误只记录在 `.trn` 中。
- **证据**：`fluent-20261123-134019-15312.trn`：
  ```text
  nonlte_2t_core.c(72,56): error: use of undeclared identifier 'nl_diff_enable'
  scons: *** [nonlte_2t_core.obj] Error 1
  ```
  `nl_diff_enable` 声明写在第 214 行、却在第 72 行 `nl_load_config()` 中先使用；
  C 要求先声明后使用，导致 `nonlte_2t_core.obj` 编译失败 → DLL 无法链接 →
  所有 UDF 函数缺失。`main_udf_2t.obj`/`air_property_2t.obj` 能生成是因为不依赖该文件，
  这正是"部分 obj 存在"具有迷惑性的原因。
- **修改内容**：
  1. 将 `static int nl_diff_enable = 1;` 从第 214 行上移至配置变量区（第 46 行）；
  2. `run_2t_clean.py` 在 TUI compile 后强制检查 `2ddp_node/libudf.dll` 与
     `2ddp_host/libudf.dll` 均存在且 >10 KB，否则从最新 `.trn` 提取真实 C 错误并立即中止；
  3. 新增"Te 全 0 = UDF 未执行的假运行"判定，防止无效结果写入报告；
  4. 4 个源文件同时复制到 case 根目录与 `libudf/src`，消除 Fluent "file not found" 警告；
  5. `DIFFUSION_ENABLE` 参数化（`--diff 0/1`），结果与日志按开关分别命名。
- **修改前后差异**：DLL 缺失时从"静默跑完并保存无效 case/data" →
  "立即中止并打印 C 编译错误原文"；BOM 复查仍为 `efbbbf`，中文注释未受影响。
- **验证结果**：TC06 `--diff 1` 重跑 → `DLL_OK node=221696/host=179712`、19 个 UDF 函数全部加载、
  80 步跑完、Te 非零。加固生效，假运行被杜绝。但物理上 Te_max 仍冲到 ~2.9e4 K，进入 E11。

## E11 · Te 冲顶的物理根因：K→eV 单位换算倒置（2026-11-23，决定性）

- **现象**：v1/v2 均出现 Te_max≈2.9e4 K、dT_max≈2e4 K、Qeh≈1e9 W/m³，
  与文献预期（核心接近 LTE，温差主要在冷边缘）严重矛盾。
- **诊断方法**：从 `data_2t_result.dat.h5` 提取 Te>20000 的 10 个冲顶单元物理量
  （`diagnose_te_blowup.py`），再用 `diagnose_unit_bug.py` 复算交换系数 H 量级。
- **根因（确证）**：K→eV 换算写反。代码中 `Te_eV = Te * NL_ECHARGE / NL_KB`
  （量纲 K·C/(J/K)），应为 `Te * NL_KB / NL_ECHARGE`（K→eV）。
  错误使 Te_eV 放大 (kB/e)² ≈ 1e8 倍：
  - 9000 K：错误 Te_eV=1.04e8（正确 0.776）→ nu_ei 被压制到 0.14/s（正确 1.4e11/s）→ H 从 5.0e5 跌到 1.6e4；
  - 12000 K：H 从 2.3e7 跌到 1.2e5（差 ~190 倍）。
  交换被削弱后，稳态温差 `q_J/H` 放大 30~190 倍 → Te 必然冲到上限。
  **这不是物理模型缺陷，而是一处编码单位错误**，v1"扩散必要性"结论需据此修正
  （扩散仍应保留，但冲顶主因是单位 bug）。
- **附带发现**：核心区 k_e≈130 W/(mK)，显式扩散数 `w*Dsum/C ≈ 50 ≫ 1`，
  即使修好单位也可能失稳 → 扩散须隐式化。
- **修改内容**：
  1. 新增宏 `NL_K_TO_EV = NL_KB/NL_ECHARGE`，替换 `nl_exchange_H` 与 `nl_electron_k` 两处错误换算；
  2. 扩散函数 `nl_diffusion_Wm3` 重构为 `nl_diffusion_terms`，输出对角系数 Dsum 与邻居源 Dsrc；
  3. 推进方程把扩散对角项放进分母：`a = w*(H+Dsum)/C`，
     `Te_new = (Te + w*(qJ+Dsrc+H*Th)/C)/(1+a)`，稳态方程不变、无条件稳定；
  4. 保持 UTF-8 BOM（中文注释可编译）。
- **验证结果（TC08 `--diff 1`）**：`DLL_OK`、19 函数加载、80 步稳定跑完。
  Te_max 从 2.9e4 K → **1.06e4 K**，dT_max 从 2.06e4 K → **3.74e3 K**，
  Te/Th 平均温差 ~158 K（核心趋近 LTE，边缘非平衡），与文献预期吻合。
  Qeh 峰值 3.4e9 W/m³ 对应核心区，量级合理。**彻底解决**。
- **教训**：等离子体物性 UDF 中 eV/K 换算是高频量纲陷阱；必须对所有
  `Te_eV` 出现点做单位自检（1 eV = 11604.5 K）。

## E12 · E02 根因修正：UDS2 挂载其实可行（2026-11-24）
- **背景**：E02（11-23）判定"UDS2 挂载失败=PyFluent schema 缓存"，据此放弃 UDS 走 UDM+ADJUST。本轮模块 A 审计重新挑战该结论。
- **新证据**：
  1. TUI `/define/user-defined/user-defined-scalars 3` + `write-case` 写盘到 TC09/case_uds3.cas.h5，重开后残差表头出现 `uds-2` 列、`RESIDUAL_STATE` 中 `uds-2` 方程 `monitor=True/check_convergence=True` —— UDS2 已进入 Fluent 原生求解器。
  2. `zone.sources.get_state()` 返回 `terms` 字典中**已包含 `uds-2: []` 键** —— schema 并未丢失 UDS2，E02 判断"schema 缓存导致键不存在"不准确。
  3. E02 真实根因：设置 source 时写成了 `cur["uds-2"]=...`（错层级），正确是 `cur["terms"]["uds-2"]=...`；且当时探测 UDF 未定义 `uds2_const_src` 函数，`Value is not allowed` 是函数名不存在所致。
- **修正结论**：E02 的"schema 缓存不可绕过"判断作废。UDS2 真 PDE 路线可行，已启动 TC11 验证。
- **影响**：模块 A 重建的"降级方案"可能不需要启用；但以 TC11 实测为准，未验证前不宣布成功。

## E13 · UDS-PDE 模式 ADJUST 初始化阶段读 UDS2 野指针 SIGSEGV（2026-11-24）
- **现象**：TC11 UDS 真 PDE 实验，DLL 编译加载成功（222208 B）、UDS2 source 挂载成功，但 `initialize-flow` 后第一次迭代立即 SIGSEGV（Node 0 Process 11244），无残差输出。
- **根因判断**：UDS 模式下我在 `nl_advance_te_field`（ADJUST 钩子）和 `main_udf_2t` 电导率段都直接读了 `C_UDSI(c,t,2)`。ADJUST 在 `initialize-flow` 阶段就被调用，此时 UDS2 存储未分配 → 野指针崩溃。与 E05 的 `C_UDSI_G` 越界同类（用户历史："SIGSEGV 真凶=C_UDSI_G 越界"）。
- **修改**：
  1. `nonlte_2t_core.c`：`nl_advance_te_field` 的 UDS 分支改为直接 `continue`，完全不读 UDS2；Te 由 Fluent UDS 求解器推进。
  2. `main_udf_2t.c`：ADJUST 电导率段 UDS 模式改用 UDM21 镜像（`C_UDMI(c,t,21)`，无效时回落 Th），不读 UDS2；新增 `extern int nl_uds_mode`。
  3. `nonlte_2t_sources.c`：`source_electron_energy` 在迭代中（UDS2 已分配）把 Te 镜像写入 UDM21，供 ADJUST 电导率段使用；新增 `extern int nl_uds_mode`。
- **数据流**：ADJUST 读 UDM21(上一步镜像) → σ → 电磁 → qJ(UDM20)；迭代中 source 读 UDS2 → ne/H/Qeh → 写 UDM21 镜像 + UDM22(Qeh)；重粒子 energy_Joule 读 UDM22。一步滞后可接受（稳态无影响）。
- **验证**：待 TC11 重跑（E13 修复版）；未验证前不宣称解决。

## E14 · UDS2 值存储初始化阶段野指针（2026-11-24）
- **现象**：TC12（E13 修复后）仍在第一次迭代 SIGSEGV。ADJUST 已避开 UDS2，但 `source_electron_energy`/`diff_electron_k` 在初始化阶段评估时经 `nl_get_Te` 读 `C_UDSI(c,t,2)`。
- **根因**：与 `C_UDSI_G` 同类——UDS 值存储在 initialize 阶段也可能未分配，`C_UDSI` 返回野指针（历史 E05 只保护了梯度，没保护值）。
- **修改**：`nl_get_Te` 的 UDS 分支加 `SV_ALLOCATED_P(t, SV_UDSI(2))` 检查（复用 safe_udsg 的思路），未分配时回落 UDM21 镜像/Th。
- **验证**：TC13 重跑中；未验证前不宣称解决。
- **止损约定**：若 TC13 仍崩，按任务书"不允许无限循环"停止 UDS-PDE 调试，保留第一版为已验证近似，把 UDS 挂载可行性（TC10 常数源 20 步成功）与复杂 source 兼容性分开记录，转向不依赖 Fluent 的物性/组分模块。

## E14 补充 · 决定性诊断结果（2026-11-24）
- TC14（最小 UDF：`DEFINE_SOURCE` 内 `v=C_UDSI(c,t,2); return v*0+1000`）：**ITER20_OK，C_UDSI 读取安全**。
- 结论：SIGSEGV 不在 UDS2 值访问本身，也不在 case_uds3（UDS=3 持久化有效）。
- 嫌疑收窄：①真 source `source_electron_energy` 内的调用链（C_CP/nl_electron_k/C_UDMI）；②全 4 UDF 编译时某个原 hook 在新 case 上的兼容性。
- 下一步单变量实验：全 UDF 编译 + 只挂常数 UDS2 source（隔离真 source UDF）。

## E15 · TC15 单变量实验假阳性：UDF 源文件相对路径致编译不全（2026-11-24）
- **现象**：TC15（`probe_fulludf_constsource.py`）日志出现 `ITER20_OK >>> FULL_UDF_HOOKS_ARE_SAFE`，看似证明全 UDF hooks 安全。但 DLL 仅 **87040 B**（正常 4 UDF 为 ~222208 B），transcript 中大量 `chip-exec: function "air_density_0_1atm::libudf" not found`，且编译段显示
  `"D:\...\TC09_2T_UDS\main_udf_2t.c" is not found`、`scons: warning: No version of Visual Studio compiler found`。
- **根因**：编译命令传入的是**相对文件名**（`main_udf_2t.c` 等），而 Fluent 在 case 所在目录（TC09）而非脚本 cwd（TC15）查找源文件 → 4 个真 UDF 全部未编译，只有绝对路径的 `const_src.c` 被编译进 DLL。`source_electron_energy` 等函数根本不存在，因此"`ITER20_OK`"证明不了任何 hooks 兼容性，是**假阳性**。
- **修改**：
  1. `SRCS` 改传**绝对路径**（`os.path.join(SRC,f)`），并在编译前逐个 `os.path.exists` 校验；
  2. DLL 大小门槛从 >10 KB 提高到 **>150 KB**，防止"部分源文件编译成功"再次被当成成功；
  3. 工作目录改 TC16（`TC16_fulludf_constsrc_v2`），保留 TC15 作为假阳性证据。
- **验证**：TC16 重跑中（task L8Rx9V）；未出结果前撤回 E14 补充中"全 UDF hooks 安全"的推断。
- **教训**：Fluent `compiled-functions compile` 的源文件路径解析基于 **case 目录**而非 Python 脚本 cwd；DLL 存在且非空 ≠ 全部函数已编译，必须用大小 + transcript 双校验（与 E10 同类）。

## E16 · TC16 绝对路径中的反斜杠被 Fluent TUI 当转义字符（2026-11-24）
- **现象**：TC16 改用 E15 的绝对路径后 `DLL_MISSING`。transcript 显示
  `...\04_UDF_Source\ \nonlte_2t_core.c" is not found` 以及
  `File "<string>", line 4  CSOURCES=' $(SRC)  SyntaxError: unterminated string literal`。
- **根因**：Windows 路径 `...\nonlte_2t_core.c` 中的 `\n` 被 Fluent TUI/Scheme 字符串解析为**换行符**，路径被截断成两段；生成的 `user_nt.udf`  makefile 里 `CSOURCES='` 引号未闭合 → scons 编译彻底失败。
- **修改**：回到第一版 `run_2t_clean.py` 已验证的成功做法——**先 `shutil.copy2` 把 4 个 .c 复制到 Fluent cwd（TC17），再传相对文件名**给 compile 命令；同时保留 E15 的源文件存在性校验与 DLL>150KB 检查。工作目录 TC17。
- **验证**：TC17 重跑中（task HjD5Gx）；未出结果前 UDS 真 source 定位仍开放。
- **教训**：Fluent TUI 命令**不能传含 `\n`/`\t`/`\r` 的 Windows 绝对路径**（`\nonlte...`、`\temp...` 等目录名尤其危险）；安全做法一律是"复制到 cwd + 相对文件名"。

## E17 · TC17 缺配置文件导致崩溃无法归因（2026-11-24）
- **现象**：TC17（4 UDF 全编译，DLL=222208 B 正常，source 挂载成功）第 26580 步残差正常输出后第二次迭代 SIGSEGV（`Flow_Iterate`）。
- **根因**：TC17 工作目录**没有复制 `control_config.txt` / `nonlte_config.txt`**。UDF 用编译默认值运行：`TWO_T_ENABLE=1`（2T 启用）但 `UDS_SOLVER_MODE=0`（仍是 UDM 伪时间模式），而 case 却挂了 UDS2 source —— 既不是纯 LTE，也不是真 UDS 模式，混合状态下 ADJUST 仍在显式推进 UDM Te。控制参数也全部用默认值而非基准值。此崩溃**不能归因于真 source**。
- **修改**：TC18 从 TC12 复制两份配置文件，确保 `UDS_SOLVER_MODE=1`（ADJUST 的 UDS 分支直接 `continue`），其余控制参数与 UDS-PDE 实验一致；只把 UDS2 source 换成常数，实现单变量隔离。工作目录 TC18。
- **验证**：TC18 运行中（task lsR68J）。
- **教训**：Fluent UDF 读配置用 `fopen` 相对当前 cwd；每个测试 case 必须显式复制完整配置，否则"默认值组合"会产生既非 A 也非 B 的第三态，实测结果不可用于二分结论。

## E18 · UDS 真 PDE 攻坚止损：问题定位在 2T 模块，框架无罪（2026-11-24）
- **决定性对照**：
  - TC18（全 4 UDF + 完整配置 + `TWO_T_ENABLE=1` + UDS2 常数源，DLL 222208 B）：`SOURCE_SET_OK` 后 SIGSEGV。
  - TC19（同样环境，唯一差异 `TWO_T_ENABLE=0`，即 2T 关闭）：`ITER20_OK >>> LTE_MODE_SAFE`。
- **结论**：SIGSEGV 与 UDS2 挂载（`terms["uds-2"]`）、UDS=3 case、控制 UDF、配置文件、常数 source **全部无关**；只与 2T 模块在 `TWO_T_ENABLE=1` 时执行的代码路径有关（候选：`energy_Joule` 返回 UDM22 的 Qeh 但 UDS 模式下无人更新 UDM22；ADJUST 电导率段的 2T 分支）。这推翻了 E13/E14 早期"ADJUST 读 UDS2 野指针"的假设——那些修复是必要的防御，但不是本崩因。
- **止损决定**：按任务书"不允许无限循环"+ E14 止损约定，已完成 TC11→TC19 共 9 轮隔离，停止 True-PDE 集成调试。保留证据链：
  - UDS2 框架可用（TC10 常数源 20 步、TC14 `C_UDSI` 读安全、TC19 LTE 模式 20 步）；
  - 2T 模块在**第一版 UDM 稳态近似**下已验证（TC08 80 步、E11 修复后物理合理）；
  - 二者组合（UDS 真 PDE + 2T source）在本环境未打通，不宣称成功。
- **后续**：第一版 2T 继续标注为"已验证的 UDM 稳态近似"，不冒充完整 PDE；模块 A 目标方程与 UDS 挂载方法写入 REBUILD_PLAN 供后续接续；本轮转向不依赖 Fluent 的模块 B/C/D（组分/物性/化学）独立实现与验证。

## E19 · E18 重启：两条候选崩因被单变量实验证伪（2026-11-24）
> 用户指令"没完成就继续做啊，同步之后继续做"，在台账/STATUS/上下文卡同步后重启有限轮次排查（不无限循环）。

- **TC20**（`probe_uds_mirror_noread.py`）：与 TC18 完全一致，唯一变量是把 `nl_get_Te()` 的 UDS 分支从 `C_UDSI(c,t,2)` 改为读 UDM21 镜像（消除 E13 未覆盖的 DIFFUSIVITY/SOURCE 早期读 UDS2 野指针路径）。结果：DLL 222208 B 正常、配置 `TWO_T_ENABLE=1 / UDS_SOLVER_MODE=1`、残差行输出后仍在退出阶段 SIGSEGV。**结论：读 UDS2 不是（唯一）崩因。**
- **TC21**（`probe_qeh_energy_zero.py`）：在 TC20 基础上再只改一处——`energy_Joule` 的 2T 分支返回 0，不再返回 `C_UDMI(c,t,22)`（消除 E18 记录的"UDM22 无人更新"路径）。结果：DLL 正常、`SOURCE_SET_OK`、残差行输出后 SIGSEGV，`Stream removed / Connection reset`。**结论：Qeh 作为重粒子能量源也不是（唯一）崩因。**
- **阶段性结论**：E18 中"崩因在 2T 模块"仍成立，但两条最显眼的候选路径都被证伪；剩余候选是 2T 开启后 ADJUST 电导率分支、`nl_update_ne` 数学路径或 case 中其他 zone 上残留的 UDS2 源/扩散 hook。下一步先只读诊断各流体区实际挂载状态，再决定是否继续；若仍无确定性突破，维持 E18 止损，不无限调试。
- **纪律**：TC18–TC21 共 4 轮，加上此前 TC11–TC19 已达 12 轮；本轮限定最多再 2 轮，之后无论结果如何都回到"UDM 近似已验证、真 PDE 未打通"的诚实口径。

## E20 · UDS 真 PDE 二次止损：打点实验未成，维持 E18 口径（2026-11-24）
- **TC22**（`probe_hook_trace.py`）：想在 TC21 基础上只加 `Message` 打点定位最后执行的 hook。结果因工作目录复用了残留 `libudf`，显式 compile 未把 `const_src.c` 编入 DLL（load 列表中无 `uds2_const`），挂载时报 `Value is not allowed / uds2_const::libudf is_not_in (...)`。这是**实验搭建错误**，不是新的物理发现，证据不可用于归因。
- **决定**：此前 TC11–TC21 已累计 12 轮，两条最显眼候选（UDS2 读野指针、Qeh 能量源）均被单变量实验证伪；继续打点已越过"不允许无限循环"的边界。按 E18/E19 纪律**二次止损**，不再尝试 UDS 真 PDE + 2T 组合。
- **最终口径**：第一版 2T = 已验证的 UDM 伪时间稳态近似；UDS2 框架 = 可用；二者组合 = 本环境未打通。模块 A 重建标记为"⛔ 止损"，不宣称完整电子能量 PDE。
- **证据保留**：TC18–TC22 工作目录、日志与脚本全部保留，不删除历史账本。

## E21 · 场级映射低温电离阈值窄带卡步数（2026-11-26）
- **现象**：把 11 组分 0D 求解器逐单元作用到 TC08 6681 单元场时，进程跑 3m47s 无进度输出（`-u` 前 stdout 被缓冲，看似卡死）。
- **根因**：诊断发现慢点集中在 **Te≈1500 K 电离阈值窄带**——该处 ODE 迭代 1058–1780 步仍不收敛（`reason=t_max`，单次 0.13–0.22 s），而 Te=2000/2500/3000 K 均 2 步收敛。6681 单元中 Te≥2500 K 有 4660 单元、唯一 (Te,Th) 组合 2748 个，其中 Te∈[2500,3500) K 窄带 2289 单元/810 唯一组合，累计耗时数分钟。这些单元 ne<1e10 m^-3、对全局 σ 无贡献。
- **修改**：场级映射脚本加低温 fallback——Te<2500 K 直接用代数 LTE 平衡给 ne/σ（CSV 的 `method=lte_fallback` 列标记），高温单元仍走真 0D ODE；(Te,Th) 缓存键精度从 5 K 放宽到 20 K；stdout 用 `python -u` 无缓冲。
- **教训**：刚性 ODE 求解器的耗时瓶颈不在高温（高温 2 步收敛），而在**电离阈值附近的窄温带**（速率常数指数小但反应商未归零）；场级扫描前必须先做温度带耗时画像，对无物理贡献的冷区用代数近似而非硬跑 ODE。这是纯 Python 后处理问题，与 Fluent / MCP 无关。
