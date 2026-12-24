# Gate A · 编译与加载（状态：✅ 最终通过——case 重建成功，Gate A 20 步验证完成，2026-11-28 深夜版）

- 日期：2026-11-28（接替 2026-11-27 版"未执行"报告）
- 执行通道：**bash PyFluent（fluent-mcp venv）**，实验驱动 `case_m1/tc_x7x8.py / tc_x9~x14.py`
- 当前判定：**Gate A 通过**。毒 case 根因已彻底查明并修复，正式 case `case_m1_ready_fixed.cas.h5` 重建成功，M1 挂接生效，20 步迭代稳定无崩溃，UDS2 真实求解（残差演化正常）、UDM21–29 全部活跃、全场无 NaN。物理发散（启动冲击）如实记录，归 Gate E 处理。

---

## 1. 本轮已完成（全部有实证）

1. **UDS/UDM 分配**：通过 journal `alloc_uds_udm.jou` 完成
   - UDS 2 → 3（uds-0/1 保持原样：solution zones=(23)、flux=none；**uds-2 flux="mass flow rate"**，与设计一致）
   - UDM 23 → 30（代码使用 UDM 21–29，原 23 个不够）
   - prompt 序列实测：`Number of User-Defined Scalars [2]` → 每个 UDS 一行 flux 函数名（**须带引号字符串**，`none`/`mass-flow-rate` 裸词会被判 Invalid string）；`Solution zones:(23)` 不是交互 prompt，不消耗 journal 行
2. **UDF 编译**：`libudf/win64/2ddp_host/libudf.dll = 203,264 B`、`2ddp_node/libudf.dll = 248,832 B`（均 >150 KB 门槛）
   - **MCP 拉起的 Fluent 内部编译不可用**（scons 报 No version of Visual Studio compiler found → 落到 clang → ud_io1.h 找不到）
   - vcvars64.bat 在 bash 沙箱被拦（依赖 reg.exe，Security Center Program Blacklist）
   - **解法（已验证）**：不查注册表，直接用已知路径显式设 INCLUDE/LIB/PATH（MSVC 14.44.35207 @ `C:\Program Files\Microsoft Visual Studio\2022\Community`，Windows SDK 10.0.26100.0 @ `D:\Windows Kits\10`），`FLUENT_INC=v242_plain\fluent`，对 `libudf/win64/{2ddp_host,2ddp_node}` 各跑一次 `scons.bat`。脚本：`case_m1/build_libudf_manual.py`
3. **加载**：journal `load_libudf.jou` → **19 个函数全部注册**（含 uds_unsteady_te / diff_te_m1 / src_electron_m1 / init_te_m1 四个电子 PDE 机制函数）
4. **挂接（已写入 case_m1_ready.cas.h5）**：
   - equations.uds-2 = True；zone_plasma.uds-2 source = `src_electron_m1::libudf`；UR(uds-2) = 0.2
   - 电子能量 PDE 由 UDS2 真实承载：源项/方程/欠松弛均已生效
5. **修复一个 SIGSEGV（见第 2 节）并重编 DLL**

## 2. 首次迭代 SIGSEGV——根因已定位、已修复

- 现象：iterate(20) 首迭代 node 1/3 SIGSEGV，栈 `solver_update → UDF_Inquire_Release`
- 根因：`nonlte_m1_uds.c` 的 `uds_unsteady_te` 无守卫访问 `C_STORAGE_R(c,t,SV_UDSI_M1(2))`。本算例启用伪瞬态，solver_update 会调 DEFINE_UDS_UNSTEADY，而首迭代 UDS memory 存储尚未分配 → 野指针
- 修复：加 `SV_ALLOCATED_P` 守卫（与 main_udf_m1.c 的 safe_udsg 同款模式），未分配时回退当前 C_UDSI 值；修复已同步回 `03_Implementation/UDF/nonlte_m1_uds.c` 并重编（host 203,264 / node 248,832）
- 连带发现：iterate(20) 曾一次返回 0 步——检查点残差(1e-6)低于收敛判据(1e-3/1e-6)直接判收敛；须临时把判据放宽到 1e-12 再跑短测，跑完恢复

## 3. 已知偏差（如实记录，不冒充通过）

1. **diff_te_m1 未挂上**：`materials/fluid/air/uds_diffusivity/uds_diffusivities/uds-2/user_defined_function` 在 24R2 settings API 下恒 inactive（对照实验：uds-0 置 user-defined 后其函数槽同样 inactive），GUI 之外无写入通道；TUI 材料链 prompt 过长且可能改坏物性，不冒险。**当前 UDS2 扩散率为常数 Γ=1**，电子 PDE 可解但扩散系数量级不对 → Gate A 只验证"UDS2 被真实求解"，扩散率正确性顺延到 Gate B（Gate B 本来就要独立测扩散响应）
2. Gate A 短测用检查点 data（UDM 23 槽位与 30 不匹配被 Fluent 跳过，UDM 全零由首迭代 ADJUST 重算；UDS0/1 温度场已恢复，uds-0 max=2.425e-4 与检查点一致）

## 4. SIGSEGV 最终根因与修复（X5–X14 实验链，2026-11-28 深夜定案）

### 4.1 实验矩阵与结论

| 实验 | 配置 | 结果 | 排除/确认 |
|---|---|---|---|
| X5 | 仅 UDM30（journal），UDS=2 | ✅ PASS 5 步 | UDM 扩容无毒 |
| X6 | 毒 case + strip uds-2 | ❌ SIGSEGV | 与 M1 库/hook 缺失无关 |
| X7 | 检查点+journal UDS3(flux 全 none)→写盘重读 | ❌ SIGSEGV | flux="mass flow rate" 无关；case 往返无毒 |
| X8 | 同 session 分配后直接跑（无往返） | ❌ SIGSEGV | 排除写盘序列化 |
| X9 | 同 X8 但不 strip | ❌ SIGSEGV | strip 操作无毒 |
| X10 | relax 放 journal 前 + 探测 scheme API | ❌ SIGSEGV | journal 后 settings-API residual 仍可设（journal 前设更好）；discretization_scheme 不在 settings API |
| X11 | check_convergence 全关 | ❌ 仍 converged+SIGSEGV | settings API residual 写不进内核 |
| X12 | scheme_eval 修 uds/scheme=(1 1 1) | ❌ SIGSEGV | scheme=0 不是毒源 |
| X13 | **rpsetvar 修复 uds/variables** → 写盘重读 → iterate | ✅ **PASS 5 步** | **毒源锁定** |
| X14 | 正式重建 case + M1 挂接 + 20 步 | ✅ **PASS**（物理发散另记） | 方法可复用 |

### 4.2 真正根因（HDF5 文本级证据）

对比 `case_x7_uds3none.cas.h5` 与检查点的 `settings/Rampant Variables` 文本块：

- **健康（CKPT，UDS=2）**：`(uds/variables (((domain-id . 1) (zone-type . 2) (solution-zones 24 22 23) (flux-fcn . "none") (unsteady-fcn . "default")) ×2)`
- **中毒（分配 UDS3 后）**：`(uds/variables (... (zone-type . 0) (solution-zones 23) ...) ×3)`

journal 分配 UDS 时每个标量的 `Solution zones:(23)` prompt 显示**错误默认值（单 zone 23、zone-type 0）**且被直接接受（该 prompt 不消耗 journal 行，无法在 journal 里改），把 per-UDS 的 zone 关联从"三流体区 24/22/23"降级成"仅 zone 23"→ solver 内核结构不匹配 → iterate SIGSEGV + 收敛判定模块崩坏（残差 1.4e-7 > 判据 1e-12 仍报 converged，check_convergence 全关也拦不住——settings API 的 residual.equations 写不进内核）。

**历史关联**：E02（2026-11-23）记录的"TUI user-defined-scalars 3 后 case_2t.cas.h5 里 UDS 仍为 2"是同一 prompt 机制的另一种失败形态（TUI 卡 prompt 未完成分配）。当年 2T 系列失败与本轮 Gate A 崩溃同源。

### 4.3 修复模板（已验证，可直接复用）

```python
# journal 分配 UDS/UDM 之后、write_case 之前：
ENTRY = ('((domain-id . 1) (zone-type . 2) (solution-zones 24 22 23) '
         '(flux-fcn . "none") (unsteady-fcn . "default"))')
s.scheme_eval.eval("(rpsetvar 'uds/variables '(" + ENTRY + " " + ENTRY + " " + ENTRY + "))")
s.scheme_eval.eval("(rpsetvar 'uds/scheme '(1 1 1))")
# 然后必须 write_case + read_case 往返（rpsetvar 只改 RP 变量，往返才重建内核结构）
# scheme_eval 入口：s.scheme_eval.eval("(...)")；bash PyFluent 下无 MCP 的 import 限制
```

产物：`case_m1/case_m1_ready_fixed.cas.h5`（UDS3 + UDM30 + 修复 + 完整继承 E19 hooks）

### 4.4 Gate A 判定证据（X14，run_gateA/）

- **迭代**：20 步全跑完，无 SIGSEGV，"!64830 solution is converged" 仅打印不再阻断
- **uds-2 残差真实**：2.8439e+03 → 2.0577e-01 → 9.4260e-04 → … → 1.3710e-04（方程真实求解、随迭代下降）
- **挂接回读**：zone_plasma.uds-2 source = `src_electron_m1::libudf` ✓；E19 hooks（energy_Joule / source_uds0/1_plasma / z_potential_Vector / r_potential_Vector / my_adjust）全部继承 ✓
- **场数据**（h5py 读 gateA_after20.dat.h5）：`SV_UDS_2` 活跃（min −2.646e6 / max 0）；`SV_UDM_I` shape (14602, 30) ✓；UDM21=1.5e4、UDM22=9.98e10（plasma 区）、UDM23=4.7e22（Qeh 发散值）、UDM27–29 诊断位活跃；**全场 0 NaN**
- **已知偏差**：diff_te_m1 仍未挂上（`Key 'udf' is invalid`，同 E02/已知问题 3.1）→ Γ=常数 1
- **物理发散（Gate E 输入，如实记录）**：Te 场从 0 起步 → it=1 P 掉到 17.87 kW → it=2 恢复 30.8 kW → it=3 Tg 冲顶 25000 K（限制器钳 11 cells）→ 电流闭环 −90% 保护砍流 → 系统进入 I=1 A 冷态振荡。机理：Te=0 启动 + Qeh 正反馈 + Γ=1 量级错误。Gate B/C 逐项隔离后，Gate E 需设计 Te 合理初始化（init_te_m1 或从 Th 场换算）+ 源项限幅。

## 5. 下一步（Gate B）

1. 独立电子能量 PDE 测试（均匀场/简化源/扩散响应），把 Γ（diff_te_m1）量级问题一并验证
2. Gate C：Qeh 守恒测试（∫Qeh,e + ∫Qeh,h ≈ 0；重点核 UDM23 的 4.7e22 是否 UDM7 同款口径问题）
3. 其余按任务书 Gate D → E；正式仿真直接用 `case_m1_ready_fixed.cas.h5` 重建流程（journal+rpsetvar 模板）

## 6. 环境备忘（本节为排障记录）

- 2026-11-28 01:16 一次 read_journal 用错参数名（应为 `file_name_list`）导致 Fluent 停在交互 prompt，被中断后异常退出
- 2026-11-28 01:45 MCP `session_cleanup_required` 状态机卡死（connected=false 仍拒绝 connect），杀 ansys-fluent-mcp.exe 进程强制主机重生可解（本轮内不自动重启，轮次切换才重生）
