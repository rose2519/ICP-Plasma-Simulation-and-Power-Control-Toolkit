# 外部 UDF 对照评审（2026-12-11）

> 历史版本记录。仅适用于文中对应的试验。当前配置与续算入口见[项目状态](CURRENT_STATUS.md)。

对照对象：`D:\Research\plasma_github` 下三个开源项目
对照基准：本项目 `src/udf/main_udf.c`（v0.20，1012 行，2D 轴对称 LTE ICP）

---

## 0. 先说清"可比性边界"

| 项目 | 物理对象 | 电磁模型 | 与 ICP 的可比性 |
|---|---|---|---|
| `Multiphyscs-modelling-of-thermal-plasma` (J. Huo, UConn) | 电极式热等离子体电弧 + Cu/PA66 烧蚀，3D 瞬态 | 电流连续性 `∇·(σ∇φ)=0` + 磁矢势泊松 `∇²A=-μ₀J`（准稳态，60 Hz） | **中高**：同属 LTE 热等离子体、同用 UDS 存 A、同有焦耳热/洛伦兹力；但无感应耦合、无 RF |
| `EHD-in-point-to-ring-corona` | 针-环电晕放电，2D 轴对称 | 泊松方程 + 电荷输运（自定义 UDS 通量） | **低**：冷等离子体，无热源、无磁 |
| `Ga75In25-3D-MHD` | 液态金属电磁搅拌，3D | 解析旋转磁场近似，不求解 EM 场 | **低**：只有洛伦兹力项 |

**结论**：可借鉴的是**工程实现范式**与**辐射/物性处理**，不是感应放电方程本身。不要指望把它们的 A 方程搬过来——它们的 A 由外加电流源驱动（`S=μ₀J`），你的 A 由自身感应电流驱动（`S=μσωA_i - μσ(u·∇)A`），是完全不同的数学结构。

---

## 1. 项目三（最值得读）：它的 UDF 是怎么组织的

### 1.1 三文件分层

```
headfile1.h        4.4 KB   —— 类型定义 + 60 个函数原型（纯 API）
functionfile1.c   45.4 KB   —— 2012 行，表格库实现（文件解析 / N 维插值 / P1 吸收系数分段）
main_udf.c        47.7 KB   —— 953 行，仅放 Fluent hook（36 个）
```

对比你：单文件 1012 行，物性表另开一个 686 行的 `.c`。你的分层其实更干净（表与逻辑分离），但他们把"表格读取/插值"抽成了独立库，可以复用到任意算例。

### 1.2 UDM 用 enum 而不是数字

```c
enum UDM { UDM_Bx, UDM_By, UDM_Bz, UDM_Bmag, UDM_Jx, ..., UDM_RadFlux };  /* 36 个 */
```
之后全程 `C_UDMI(c,t,UDM_Jmag)`。你用 `C_UDMI(c,t,6)` + 行尾注释。**这是本项目已踩过的坑的直接解药**（UDM23/30 混乱、UDM 编号错一行就静默算错）。

### 1.3 启动自检：UDS 数量不够直接报错

```c
DEFINE_ADJUST(A_uds_number_check,domain)
{   if (n_uds < N_REQUIRED_UDS) Internal_Error("not enough user-defined scalars allocated");   }
```
你没有这道闸门。UDS 数量配错时，你的代码会一路读垃圾场算到 15000 步才"看起来不对"。

### 1.4 三道数据有效性守卫

```c
if (!Data_Valid_P()) return;                                  /* 整函数级：场还没准备好就直接退出 */
if (NULL != THREAD_STORAGE(thread,SV_UDS_I(0)) &&             /* zone 级：该 zone 有没有 UDS0 */
    NULL != T_STORAGE_R_NV(thread,SV_UDSI_G(0)))              /* 以及它的梯度存储 */
{ ... }
```
你有 `safe_udsg()`（单元级、读梯度时守），但没有前两道。三者互补，不重复。

### 1.5 并行三件套齐全

```c
if (PRINCIPAL_FACE_P(f,tf)) { ... }        /* 面循环只算主面，避免重复计数 */
CurrentInput_area = PRF_GRSUM1(CurrentInput_area);   /* 跨分区求和 */
node_to_host_real_1(CurrentInput_area);              /* 结果广播到 host 供 Message 打印 */
```
你有 `PRF_GRSUM1`，但**没有 `PRINCIPAL_FACE_P`（因为完全没有面循环）**，也没有 `node_to_host`。

### 1.6 物理模块化：每个 hook 只干一件事

| hook | 职责 |
|---|---|
| `A_Sigma_update` (EXECUTE_AT_END) | 只更新 σ（存进 UDM_ECond），外加算下一步的电流幅值 |
| `B_Maxwell_Equation` (ADJUST) | 只由 UDS 梯度算 E、J、B、F，全部落 UDM |
| `C_ArcRoot_Energy` (ADJUST) | 只做电极根部能量平衡（离子轰击/电子俘获/传导/蒸发） |
| `D_Wall_ablation` (ADJUST) | 只算烧蚀质量流率 |
| 6 个 `DEFINE_SOURCE` | 全是"读 UDM 直接返回"的薄壳 |

**关键设计**：源项本身不算物理，物理全在 ADJUST 里算完存 UDM，源项只做搬运。这样调试时可以在任意时刻冻结/检查中间场。你的做法相反——源项里现算现用（`source_uds0_plasma` 里现取 σ、现取 a/b），中间量只有 UDM7/20 少数几个落盘。

### 1.7 σ 走 `DEFINE_DIFFUSIVITY`，让 Fluent 隐式组装

```c
DEFINE_DIFFUSIVITY(Air_Econd,cell,thread,i)   /* UDS 的扩散系数 = σ */
{  ...; C_UDMI(cell,thread,UDM_ECond)=FindApproximation(...);
   if(<SIGMA_MIN*Econd_adjust) return SIGMA_MIN*Econd_adjust;
   return UDM_ECond*Econd_adjust;  }
```
对电流连续性方程，把 σ 放进扩散系数能让 Poisson 方程隐式求解（对角占优），比放进源项稳得多。你的 A 方程扩散系数是常数 1/μ，σ 全在源项里——这是 RF 感应方程的结构决定的，但也意味着**没有隐式阻尼**（见 §3 第 6 条）。

---

## 2. 物理能力对照

| 能力 | 他们（项目三） | 你（v0.20） | 差距性质 |
|---|---|---|---|
| 电磁场 | φ（UDS0）+ Ax/Ay/Az（UDS1-3），DC/AC 准稳态 | ar/ai（UDS0/1），RF 时谐复数 | 不同物理，不可移植 |
| 辐射 | **DOM，6 个灰带**，吸收系数按 (T,p,Y) 查表插值，`DEFINE_GRAY_BAND_ABS_COEFF` | **无** | ★ 真实缺口 |
| 组分/烧蚀 | 3 组分 + 表面反应 `DEFINE_SR_RATE` + Langmuir 蒸发 | 无 | 非必需（你的工况不烧蚀） |
| 物性 | 运行时读 txt，**4 维插值**（Y_Pa66, Y_Cu, T, p/p₀），带导数 | 编译期写死 298 点，1 维（T），线性插值 | 各有优劣，见 §4 |
| 边界 | 电流密度 profile、壁面热流诊断 | 无面循环（全为体源） | 你想做能量审计就得补 |
| **功率闭环** | **没有**（给定电流，算到收敛） | **D3 β 律 + 5 种保护 + 断点续跑 + 23 列日志** | ★ 你领先，别丢 |
| 求解器控制 | 无 | URF/Coupled/降额/地板/限幅 | ★ 你领先 |
| 求解维度 | 3D 瞬态 | 2D 轴对称稳态 | 你的算例更省 |

---

## 3. 你该改的（按性价比排序）

### P0-1 · 功率积分改用 `begin_c_loop_int`（真 bug）

**位置**：`main_udf.c` 第 471、483 行（`my_adjust` 里的功率/极值统计循环）

**问题**：`begin_c_loop` 在并行下会遍历**含 ghost 单元**的全部单元，配合 `PRF_GRSUM1` 会把分区边界的单元重复计入。你控制的 30 kW 正是由这个积分算出来的，一旦并行跑（哪怕 2 分区），读数偏高 → 控制器误判"功率够了" → 实际沉积功率偏低。

**改法**：三处 `begin_c_loop` → `begin_c_loop_int`（只留统计用；赋值型循环可不动）。

**验证**：同一 case 分别用 1 分区和 4 分区跑 200 步，`P_plasma_W` 差异应 <0.1%；若改前差异 1–5%，即坐实。

### P0-2 · 加启动自检（10 行，防"算到一半才发现"）

```c
if (n_uds < 2) Internal_Error("ICP: need 2 UDS (ar, ai)\n");
if (n_udm < 21) Internal_Error("ICP: need >=21 UDM\n");
```
放在 `my_adjust` 最前面，第 1 次迭代就会炸，而不是 15000 步后。

### P0-3 · UDM 改 enum

把散落的 `C_UDMI(c,t,0..20)` 换成 `enum { UDM_SIGMA, UDM_AR, UDM_AI, UDM_BR, UDM_BI, UDM_BMAG, UDM_A2, UDM_Q, UDM_FR, UDM_FZ, UDM_AR_R2, UDM_AI_R2, UDM_ER, UDM_EI, ..., UDM_Q_USE }`。

成本：一次全文件替换 + 编译。收益：以后再加 UDM 不会串号。**这是你项目里最容易致命又最便宜修的一类错误。**

### P1-1 · 源项瘦身：物理算在 ADJUST，源项只搬运

现状：`source_uds0_plasma` 里现算 `μσ ω a_i - μσ(u·∇a) - μσ a/r²`，每次调用重算一遍（Fluent 每个单元每次迭代都会调）。改成：`B_Maxwell` 式 ADJUST 里把 `Sa_r / Sa_i / q_J / F_r / F_z` 全算进 UDM，源项只 `return C_UDMI(c,t,UDM_SA_R)`。

好处：① 逻辑集中，② 可在任意时刻 dump 中间场做审计，③ 省重复计算。

### P1-2 · 面循环模板 + 壁面热流诊断

你目前没有面循环，所以**无法做能量闭合校验**（入口焓流 + 沉积功率 = 出口焓流 + 壁面损失）。补一个 `DEFINE_ADJUST`，用 `begin_f_loop` + `PRINCIPAL_FACE_P` + `F_AREA` 统计各边界的 `F_FLUX`，再加 `F_STORAGE_R(f,tf,SV_HEAT_FLUX)` 拿壁面热流。

这一步做完，你才能回答"30 kW 里有多少被壁面吃掉"——现在只能靠猜。

### P1-3 · `Set_User_Scalar_Name` 给场命名

```c
DEFINE_ON_DEMAND(name_fields)
{  Set_User_Scalar_Name(0,"UDS0: A_real");  Set_User_Scalar_Name(1,"UDS1: A_imag"); ... }
```
切面云图时不用再对编号。5 行代码。

### P2-1 · ★ σ 的冷态处理：把"打底"换成"温度平移"

他们：
```c
Ysh[2] = C_T(cell,thread) + Tcompensate;   /* Tcompensate = 2000 K */
if (Ysh[2] > 30000.0) Ysh[2] = 30000.0;
sigma = FindApproximation(Ysh,&table,Num_Sigma);
if (sigma < SIGMA_MIN*0.9) sigma = SIGMA_MIN*0.9;   /* SIGMA_MIN=1e-5 S/m */
```
你：`T < 4550 K → σ = 1 S/m`（常数地板）。

**区别在形状**：他们平移横坐标，σ(T) 曲线形状完整保留，只是整体左移 2000 K；你给常数地板，`T<4550 K` 区间**完全没有 σ 的温度依赖**，于是低温区任何一点温度扰动都不改变电导率，形成"低温–低σ–大电流"的自洽死区——这正是你 10 kW 工况 Tmax 只有 3346 K、焦耳峰内移 15 mm 的总根子。

**建议**：改成 `σ = σ_table(T + ΔT)`，ΔT 从 500 K 起扫（500/1000/1500/2000），地板降到 `1e-3 S/m` 量级；配合原有的 σ 下限保护。预期：10 kW 工况 Tmax 上升、焦耳峰位置向 3.5 mm 靠拢、冷启动不再依赖"假电导率"。

**验证**：30 kW 工况 Tmax 仍应在 8999±300 K（不能因为改 σ 把已验证的基线带偏）；10 kW 工况重点看焦耳峰位置。

### P2-2 · 辐射（v2 必修）

他们用 DOM + 6 灰带，吸收系数按 (T, p, 组分) 查表。你的 9027 K vs 文献 8507 K 差 +6.1%，量级上与"缺辐射"相符（净辐射损失随 T⁴ 上升，高温区被高估）。80 kW 级工况这个偏差会放大。

最小可行路径：先上 **P1 模型 + 单一灰气体吸收系数 k(T,p)**（不做分带），验证 Tmax 下移 5–8%；再考虑分带。表结构可以直接照抄他们的 `P1_TABLE`（分段线性 + dP/dT 导数）。

### P2-3 · `dS[eqn]` 给一点隐式阻尼

他们（MHD 项目）示范了正确用法：
```c
dS[eqn] = -0.5*SIGMA*B_MAX*B_MAX*(z*z)/(r*r);   /* ∂F_x/∂v_x，负值=阻尼 */
```
你 9 个源项全是 `dS[eqn]=0.0`（纯显式）。对 `-μσ a_r/r²` 这类自项，可以给出 `dS[eqn] = -μσ/r²`（符号取"降低残差"的方向），让近轴单元不再靠全局松弛硬压。

**风险**：dS 符号错会让方程发散，必须逐项推导、单元测试（单单元固定场，看残差是否单调下降）。这是"能做但别急着做"的一条。

---

## 4. 不要照抄的三件事

1. **表的加载依赖人工 ON_DEMAND**：他们 `#define LoadTableAtCaseStart 0`，`DEFINE_EXECUTE_AFTER_CASE` 里那段读表代码实际被 `#if` 关掉了，真靠用户手动点 `A_mixture_property_table`。忘了点 → `FindApproximation` 在空表上跑 → 静默返回垃圾物性。**这和你在 v0.20 修的"config 静默失效"是同一类事故**。你的"写死进源码"在可靠性上是对的，别退回去。
2. **物理常数写死 zone ID**：`#define cellzone_air 18 / cellzone_anode 16 / ...`，换网格必崩。你已经被 zone 23→12 坑过一次，别再引入。
3. **`Maximum_energy_source 8e13` 这类硬钳不留痕迹**：钳了也不计数。你的 `Q_GROWTH` 至少有 `q_active` 标志进日志——保持这个习惯。

另外 `7kv.c` 里 `DEFINE_SOURCE(charge_source)` 在 `#if !RP_HOST` 分支外**没有 return 语句**，host 线程下是未定义行为（能编过，实际不调用）。属于"能跑但不能学"的写法。

---

## 5. 你领先、别在改造中弄丢的东西

1. **闭环功率控制**：三个项目全都只给"给定电流/电压 → 算到收敛"，没有一个是控功率的。你的 D3 β 律 + 5 模式降额 + 功率地板 + 断点续跑 + 23 列日志，这套东西在开源 ICP/电弧 UDF 里是稀缺的，是仓库的核心卖点。
2. **2π 轴对称口径的显式修正**（`plasma_power = TWO_PI * PRF_GRSUM1(...)`）——他们直接乘 `factor=2π` 但没写为什么；你有实测依据（10.06 W vs 1.60 W）。
3. **数值变量的单变量隔离实验**（SIMPLE vs Coupled、URF 0.5 vs 0.7）——他们完全没有这类记录。
4. **版本追溯 + 调试档案**。

---

## 6. 建议的动手顺序

```
第 1 周（纯工程，不改物理，风险最低）
  ├─ P0-2 UDS/UDM 自检           10 行
  ├─ P0-1 begin_c_loop_int       3 处
  ├─ P0-3 UDM → enum             全文件
  └─ P1-3 Set_User_Scalar_Name   5 行
  验收：30 kW 基线重跑 3000 步，P/Tmax/I 与 v0.20 差 <0.5%

第 2–3 周（结构性改造）
  ├─ P1-1 源项瘦身（ADJUST 算物理）
  └─ P1-2 面循环 + 能量闭合审计
  验收：入口焓流 + 沉积功率 = 出口焓流 + 壁损，闭合误差 <3%

第 4 周起（物理修正，一次只改一个）
  ├─ P2-1 σ 温度平移（扫 ΔT = 500/1000/1500/2000）
  └─ P2-2 P1 辐射（单灰气体 → 分带）
  验收：10 kW 焦耳峰位置、30 kW Tmax 不劣化
```
