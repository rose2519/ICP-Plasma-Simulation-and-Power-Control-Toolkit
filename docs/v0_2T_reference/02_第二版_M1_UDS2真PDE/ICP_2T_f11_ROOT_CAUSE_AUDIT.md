# ICP 2T f11 第二层根因审计报告

**日期**：2026-12-01  
**任务**：f11 根因审计 + Gate D 准备（不调参、不改物性表、不改正式模型）  
**只读保护**：E19 基准、f8/f9/f10/f11 原始证据全部未改；所有分析产物在独立目录 `06_Results/f11_root_cause_audit/`。  
**审计工具**：系统 Python 3.10（numpy 2.1.2 / matplotlib 3.10.8）+ fluent-mcp venv（h5py 3.16.0）+ ansys-fluent MCP（只读 case 状态）。  
**证据等级**：【铁证】= 数据/源码直接证明；【强证据】= 多源交叉一致；【推断】= 物理推理，需 Gate D 验证。

---

## 0. 结论先行

**f11 熄火的办法不是调 sigma 表，也不是调控制律——是承认当前的 2T 模型在物理上还没准备好跑 30kW 闭环。**

第二层根因（为什么 Tg 从 9000K 一路降到 315K）的排序：

| 排名 | 根因                                         | 等级                                    | 一句话                                                                                                                                                                                                                                                                              |
| -- | ------------------------------------------ | ------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| #1 | **ne floor=1 → Te_phi 反算爆炸 → Qeh 被冷区伪影污染** | 铁证（field_energy_verify + qeh_spatial） | 从 UDS2 φ 反算 `Te_phi=φρ/(2.5ne·kB)`：f8 **63.8% 格子 Te_phi>15000K**，冷区 ne≤1e10 的中位 **2.9e21 K**（物理荒谬）。UDM21 显示的 Te 是被 m1_get_te 钳制到 [300,15000] 的"假象"，但 `energy_Joule` 和 `src_electron_m1` 用的 K·φ **未钳制**——Qeh 积分被冷区虚高 Te_phi 主导（f8 冷区贡献 29%，f9 冷区 −25%~+147% 剧烈震荡）。这是 9kW 赤字的真正来源。 |
| #2 | **电子池 −9kW 持续赤字**（Qg≈39kW > qJ≈30kW）       | 铁证（日志）                                | 是 #1 的后果：Qeh 被冷区伪影抬高到 39kW，超过焦耳热 30kW，电子池长期净输出，Ue 从 2.6e−2J 降到 1.4e−2J，Te 场不可维持→ne↓(Saha 指数)→H↓→热区收缩→Tg↓→σ↓→I↑→撞 2000A→功率崩塌。                                                                                                                                                     |
| #3 | **M1 非 LTE 偏离钳制 [0.5,2]×s_ref(Th)**        | 铁证（源码 + 模型复现 0.2% 误差）                 | sigma 上限被 `2×s_ref(Th)` 锁死，Th=9040K 时上限 4966 S/m，实测峰值仅 569；Th 降到 6000K 上限腰斩到 355。**不是物性表错，是钳制把物理响应截断**。                                                                                                                                                                          |
| #4 | **diff_te_m1 从未生效**（24R2 无挂接路径）            | 铁证（MCP 实测）                            | MCP 读 case：`uds/variables` 正常、3 个 UDS、`uds/scheme=[1,1,1]`，但 `uds/diffusivities` rp-var **不存在**、settings API 无 UDS 路径、TUI 被禁。UDF 里 Γ 上限 1e12→1.0 的"防黑洞修复"实际上没运行过——case 里 Γ=1 是常数。若它曾生效，本来能抑制 #1 的冷区 φ 堆积。                                                                        |
| #5 | 低温区冷格子 ne 崩塌 + 0.5×s_ref 下钳                | 强证据（场数据）                              | f8 热区 903 cells 中 Te>Th 占 68%，但 plasma 区 6500 cells 中 3946（61%）贴 SIGMA_FLOOR=1；冷区 ne ~1e13 而热区 ~1e21，差 8 个数量级。                                                                                                                                                                   |

**物性表本身无罪**：E19 表 6000/6500/7000/9040K 的 σ = 177/459/842/2483 S/m，插值线性、端点钳制、无外推、无单位错误；M1 模型在 Te=Th 时精确回表（复现误差 0.2%），LTE 极限一致性成立。**严禁改物性表的指令完全合理。**

---

## 1. 电导率模型审计

### 1.1 物性数据提取

- E19 表：`air_property_m1.c` 中 `air_T[298]`（300–30000K，步长 100K）+ `air_sigma[298]`。
  - 6000K: **177.28 S/m**；6500K: **458.53 S/m**；7000K: **842.17 S/m**；9040K: **2483.25 S/m**
  - 4550K 以下 E19 主 UDF 打底 1 S/m；表本身在 300–4000K 是 1e-8 ~ 1e-1 S/m 量级。
- M1 σ 是**复合模型**：`σ_out = σ_Frost/LRK(Te,Th,ne) × [σ_E19(Th)/σ_model(Th,Th,ne_LTE)]`，经 `NE_SMOOTH=0.2`、`SIGMA_SMOOTH=0.3` 滤波后，再钳制到 `[0.5, 2]×s_ref(Th)` 与 `[1, ∞)`。
  - `ne = Saha(Te; Th控制中性密度)`，3 次电离势降低迭代；`ν_en` 权重 0.74/0.20/0.03/0.03。
- **f11 实际配置**（`run_gateE/nonlte_m1_config.txt`，与编译副本 MD5 一致）：`EXCHANGE_SCALE=10.0`、`QEH_SMOOTH=0.3`、`SIGMA_SMOOTH=0.3`、`NE_SMOOTH=0.2`、`SIGMA_MODE=1`、`SIGMA_FLOOR=1.0`。
  - 注意：`03_Implementation/UDF/nonlte_m1_config.txt` 现为 `EXCHANGE_SCALE=1.0`（后续回退版），**不是 f11 用的配置**。审计以 run_gateE 副本为准。

### 1.2 插值/外推/单位/边界审计

| 项           | 结论                                                                          |
| ----------- | --------------------------------------------------------------------------- |
| 插值          | `air_interp` 线性插值，逐位复现无误                                                    |
| 外推          | 无——端点钳制 `temp<=300 → table[0]`、`temp>=30000 → table[-1]`                    |
| 单位          | σ=S/m，ν=1/s，ne=1/m³；M1 归一化保证 Te=Th 精确回 E19 表                                |
| 边界          | E19 主 UDF：`Th<4550K → 1 S/m`；M1 正式 SIGMA_MODE=1 **无此规则**，靠 SIGMA_FLOOR=1 兜底 |
| SIGMA_FLOOR | 1 S/m，f11 末态全场 6500 cells 全部贴 floor                                         |

### 1.3 固定 Th 时 Te 对 σ 的影响

- Te < Th：σ 被下钳到 `0.5×s_ref(Th)`（如 Th=6000K → ~88 S/m）
- Te ≈ Th：σ = s_ref(Th)，精确回表
- Te > Th：σ 上升但被 `2×s_ref(Th)` 封顶（Th=9040K 上限 4966 S/m）
- Te 极低（<5000K）时 Saha ne 指数崩塌，即使钳制也压不住，σ → floor

### 1.4 f11 时序关联（铁证）

`control_log.csv` 10000 行（it 99003→129000）：

| 阶段(act)    | Tg(K)     | σ_eff(S/m) | I(A)    | P(W)   | 判读                                      |   |               |
| ---------- | --------- | ---------- | ------- | ------ | --------------------------------------- | - | ------------- |
| 0–200      | 8909→8758 | 88→118     | 363     | 29981  | f11 继承场 σ_eff 仅 88（E19 在 9040K 应为 2483， | A | ²加权平均含冷区，但偏低） |
| 200–1000   | 8501→7602 | 144→165    | 317→368 | 30000  | 功率锁定，σ_eff 短暂回升                         |   |               |
| 1000–2000  | 7143→6825 | 138→108    | 600     | 29960  | **热区开始收缩**，I 明显上升                       |   |               |
| 2000–4000  | 6630→6489 | 66→33      | 1578    | 25935  | σ 崩塌加速，I 逼近上限                           |   |               |
| 4000–6000  | 5434→3261 | 9.6→1.1    | 2000    | 2152   | **I 撞 2000A 上限**，P 开始崩                  |   |               |
|            |           |            |         |        |                                         |   |               |
| 6000–10000 | 2156→316  | 1.06→1.00  | 2000    | 42→4.7 | 完全熄火                                    |   |               |

场级对比（plasma zone 6500 cells，h5py 直解）：

| 状态         | hot(T>5000) cells | Te mean/max  | ne 中位(hot) | σ 中位(hot) | 贴 floor cells   | Te>Th 比例 |
| ---------- | ----------------- | ------------ | ---------- | --------- | --------------- | -------- |
| f8（900步锁定） | 903               | 4002/9150 K  | 1.09e21    | 306 S/m   | 3946 (61%)      | 68%      |
| f9（抽血态）    | 1350              | 4249/14985 K | 3.07e20    | 576 S/m   | 3607 (55%)      | 63%      |
| f11 末态     | **0**             | 1128/3801 K  | —          | —         | **6500 (100%)** | —        |

**模型复现验证**：Python 复现 M1 σ 对 f8 热区抽样 200 格，中位相对误差 **0.2%**（预测 302 vs 实测 301）——证明下述归因不是模型实现错误。

### 1.5 σ 下降根因排序（回答任务二第7问）

|   |   |   |
| - | - | - |

|   |   |   |
| - | - | - |

1. **主因：热区物理收缩**（强证据）——hot cells 1350→903→0，|A|²加权 σ_eff 必然随之崩塌。这是流场-电磁-2T 长时标耦合的结果，不是查表错误。
2. **放大器：M1 的非 LTE 钳制 `[0.5,2]×s_ref(Th)`**（铁证）——Te<Th 区被压到 0.5×s_ref，f8 中 32% 格子 Te<Th；Th 下降时 s_ref 同步下降，形成"Th↓→σ 上限↓→qJ↓→Th↓"的正反馈。
3. **触发器：Saha ne 对 Te 的指数敏感**（铁证）——Te 从 7000→5000K 时 ne 掉 7 个数量级，H∝ne、σ∝ne 随之崩塌。NE_SMOOTH=0.2 只延缓、不改变方向。
4. **排除：物性表、插值、单位、E19 查表边界**——全部审计通过，无罪。

---

## 2. 电子能量收支审计

### 2.1 源项定义（源码铁证）

| 项        | 定义                             | 区域       | 单位       | 入口                     |                      |                         |
| -------- | ------------------------------ | -------- | -------- | ---------------------- | -------------------- | ----------------------- |
| qJ       | UDM7 raw = \`0.5σω²            | A        | ²\`      | zone_plasma 6500 cells | W/m³ → 积分 W（×2πr·dV） | 电子源 `qJ − K·phi + H·Th` |
| Qeh（气体侧） | `K·phi − H·Th`，K=Hρ/(2.5ne·kB) | 同上       | W/m³ → W | `energy_Joule` 源       |                      |                         |
| Qeh（电子侧） | 同一瞬时线性式的相反数                    | 同上       | W/m³ → W | `src_electron_m1` 源    |                      |                         |
| Ue       | `∫0.6ρ·phi·dV ×2π`             | 同上       | J        | 诊断输出（UDM22 另有滤波版 Qeh）  |                      |                         |
| Sinel    | `INEL_ENABLE=0`，恒 0            | —        | W/m³     | 未启用                    |                      |                         |
| 对流/扩散    | UDS2 默认质量通量 ρu + Γ∇phi         | 全 UDS2 域 | —        | Γ=1 常数（见第3节）           |                      |                         |

**两端口径已统一**（f10 修复）：气体侧不再读 UDM22 滤波值，改用与电子方程完全相同的瞬时线性式。f8 场验证 `phi neg_frac=0`，线性化修复有效。

### 2.2 f11 收支表（ICP_CTRL 日志，2πr 统一）

| act        | Tg(K) | qJ (W) | Qg=∫Qeh (W) | Qg−qJ (W)  | Ue (J)  |
| ---------- | ----- | ------ | ----------- | ---------- | ------- |
| 0–200      | 8909  | 29981  | −73265      | −103246    | 2.73e−2 |
| 200–500    | 8501  | 30000  | 39528       | **+9527**  | 2.64e−2 |
| 500–1000   | 7920  | 29970  | 39142       | **+9171**  | 2.31e−2 |
| 1000–2000  | 7143  | 29960  | 39590       | **+9630**  | 1.86e−2 |
| 2000–4000  | 6630  | 25935  | 36701       | **+10766** | 1.44e−2 |
| 4000–6000  | 5434  | 2152   | 22606       | +20454     | 6.41e−3 |
| 6000–8000  | 2156  | 42     | 3246        | +3205      | 4.84e−4 |
| 8000–10000 | 334   | 9.9    | 10.0        | +0.2       | 5.26e−7 |


### 2.3 闭合判断

- **方向性闭合成立**：稳态段 Qg−qJ≈+9kW，电子方程净流出 9kW，Ue 同步下降——两者方向一致，说明源项符号和流向正确。
- **⚠️ 决定性发现：Qeh 被冷区 Te_phi 伪影污染（铁证）**
  - `qeh_spatial.py` 从 UDS2 φ 反算 `Te_phi = φρ/(2.5ne·kB)`，与 UDM21（经 m1_get_te 钳制 [300,15000K]）对比：
    | 状态 | Te_phi>15000K 比例 | 冷区(ne≤1e10) Te_phi 中位 | 热区 Te_phi 中位 | Qeh 冷区贡献        |
    | -- | ---------------- | --------------------- | ------------ | --------------- |
    | f8 | **63.8%**        | **2.9e21 K**（荒谬）      | 8369 K       | 29%（mid 区另 48%） |
    | f9 | **55.8%**        | **3.5e22 K**（荒谬）      | 7004 K       | −25%~+147% 震荡   |
  - 根因：冷区 ne=1（floor）时，热区扩散来的 φ 除以极小 ne 必然给出天文数字的 Te_phi。UDM21 把它钳到 15000K 显示"正常"，但 `energy_Joule` 与 `src_electron_m1` 用的是**未钳制的 K·φ**——Qeh 积分被冷区伪影主导。这就是 9kW 赤字的真正来源，**不是物理，是 ne floor=1 的数值伪影**。
  - 这与 UDF 注释里"Γ 上限 1e12→1.0 防冷区电子能量黑洞"警告的是同一类 bug，但发生在 Te 反算链而非扩散系数链，且 f10 的"两端口径统一"修复只统一了公式形式，**没有统一 φ 到 Te 的换算口径**。
- **定量闭合未证明**：Ue 仅 0.02J，若按伪时间 dt=1s 计，9kW 会在微秒级耗尽它，而实测在 4000 act 内只降 0.012J。`DEFINE_UDS_UNSTEADY` 的 `apu=−0.6ρV, su=0.6ρVφ_old` 无显式 dt，Fluent 稳态伪瞬态时间尺度由 URF 隐式决定，**W 与 J 不在同一时间基数**。
- **残留未归因**：初始 200 act 的 Qg=−73kW（气体反向给电子 73kW）是 f11 启动瞬态（继承场不自洽），不作为根因。
- **明确判断**：**能量源项层面逐格守恒（q7≡q20、φ非负、两端口径公式统一），但 φ→Te 换算在 ne=1 冷区完全失真，导致 Qeh 系统性地被冷区伪影抬高。这是数值伪影，不是物理演化——修正后必须重跑，不得把 f11 熄火解释为"物理上就是会熄火"。**

### 2.4 4.7% 功率口径差（console 29998.52 W vs P_udm7_W 28583.53 W）

逐项排除：

| 候选                 | 结论                                                                                                      |
| ------------------ | ------------------------------------------------------------------------------------------------------- |
| UDM7 vs UDM20 定义不同 | **排除**：f8/f9 dat.h5 逐 cell 验证 `q7==q20` 恒等（rtol=1e−12）                                                  |
| 限幅器激活              | **排除**：UDM7≡UDM20 说明限幅未激活；S3 20 快照同样验证                                                                  |
| 轴对称 2π 权重          | UDF 注释实测：`Σq·2πr·dA=10.06W` = Fluent report；`Σq·r·dA=1.60W` = UDF 原值，差 2π。UDF 已修正乘 TWO_PI               |
| 积分区域               | **未排除**：console `plasma_power` 只积 zone_plasma（id 23, 6500 cells）；report-definition 的区域定义需复核是否含 coil/air |
| 统计时刻               | **未排除**：console 每 CONTROL_INTERVAL=3 步记一次；report 是单次快照                                                  |
| 伪瞬态滞后              | **合理推断**：UDM7 由 ADJUST 更新，report 读取时可能滞后一步                                                              |

**判断**：4.7% 不是 2π 错误（那会是 6.28 倍），最可能是**区域 + 时刻定义差异**。在 Gate D 中必须固定"同一迭代、同一 zone_plasma、同一 2πr·dA 权重"后重测，不得把两个不同定义的功率当同一个量。

---

## 3. diff_te_m1 扩散系数审计

### 3.1 MCP 实测证据（ansys-fluent MCP，只读 case）

```
connect_kwargs: dimension="2d", cwd=<run_gateE>
read_case: case_m1_ready_fixed.cas.h5 → 14602 cells, 3 zones, 19 UDF functions loaded
(%rpgetvar 'uds/variables) → 3×[(domain-id,1),(zone-type,2),(solution-zones 24 22 23),
                              (flux-fcn,'none'),(unsteady-fcn,'default')]   ← X13 修复生效
(%rpgetvar 'uds/scheme) → [1,1,1]
(%rpgetvar 'uds/diffusivities) → Error: rp-var-value: undefined variable
settings.setup.user_defined.scalars.scalar → missing（describe_path 确认不存在）
s.tui.* → forbidden（MCP 强制走 settings API）
```

### 3.2 根因

**Fluent 2024 R2 的 UDS 扩散率 UDF 挂接路径在当前 API 面上不存在**：

- settings API 无 `user_defined.scalars` 路径；
- rp-var `uds/diffusivities` 未定义；
- TUI 被 MCP 禁用（即使可用，历史上通过 TUI 扩 UDS 正是 X13 SIGSEGV 的根源）。

结论：`nonlte_m1_uds.c` 里的 `DEFINE_DIFFUSIVITY(diff_te_m1)` 虽然编译并加载（console 19 函数列表可见），但**从未被调用**。UDF 注释里"Γ 上限 1e12→1.0 防冷区电子能量黑洞"的修复**实际上没有生效**——case 里 Γ=1 是设置的常数值，不是该函数的输出。

### 3.3 Γ=1 的单位与物理合理性

UDS2 = φ = 2.5·ne·kB·Te/ρ [J/kg]，Γ 满足 `Γ∇φ = k_e∇Te`，故 `Γ = k_e·2ρ/(5ne·kB)`，单位为 kg/(m·s)。

- 热区估算（Te=9000K, ne=1e21, ρ=0.04）：`k_e ~ 0.04–0.1 W/(m·K)` → `Γ ~ 0.01–0.1 kg/(m·s)`。
- 冷区（ne=1）：`Γ ~ 1e18`——这正是 UDF 注释担心的"电子能量黑洞"。
- 当前 Γ=1 常数：**热区偏大 10–100 倍**（人工抹平 Te 梯度），**冷区偏小 1e18 倍**（防住了黑洞）。作为数值稳定化可以理解，但**不是物理扩散模型**。

### 3.4 挂接方案（只出方案，不改模型）

| 方案                          | 做法                                                                                                                                                       | 优点                 | 风险                |
| --------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------ | ----------------- |
| A. Scheme rpsetvar 直写（推荐先试） | 找到 24R2 真实的 UDS diffusivity rp-var 名（可能是 `uds/diffusion-coefficients` 或每 zone 的 `uds/diffusivity/zone-id`），仿 X13 模板 `rpsetvar` 后 write_case→read_case 往返 | 不动 UDF，可回退         | 变量名需实测；TUI 禁用增加难度 |
| B. 把 Γ 写进 φ 方程源项            | 在 `src_electron_m1` 里显式加 `div(Γ∇φ)` 的离散近似（面通量 UDF）                                                                                                       | 完全绕开 Fluent 挂接 API | 实现复杂，需验证通量守恒      |
| C. 常数 Γ 分区设置                | 通过 case 常数为不同 zone 设不同 Γ（热区 0.05，冷区 0.05）                                                                                                                | 简单                 | 不是真物理，仅工程近似       |
| D. 换用真实电子热导模型               | 用 Frost/LRK 混合规则计算 k_e 后按方案 A/B 挂接                                                                                                                       | 物理正确               | 需文献核实 + 独立验证      |

**独立验证设计（D-gate）**：Gate B 已在真实 E19 mesh 上证明 UDS2 是真 PDE，因此扩散系数验证可单独做：

1. 用 `ge_f8.dat.h5` 的冻结 Te/ne/qJ 场作初始条件；
2. 关闭所有源项和流动，只留 UDS2 扩散；
3. 分别用 Γ=1 常数 / Γ=0.05 / 方案 A 动态 Γ 跑 20 步；
4. 判据：Te 梯度衰减速率与解析扩散时间尺度 `τ ~ L²ρ/(Γ·2.5ne·kB·(1/ρ))` 一致；冷区无 Te 黑洞（Te 不低于 300K 以下）；
5. 通过后才允许在 Gate D 中启用。

---


## 4. 当前模型物理可信度评估

| 维度 | 评级 | 依据 |
|---|---|---|
| LTE E19 基准 | **高** | 10 万步 381A 唯一工作点，与 Yu2019 温度差 <6%，能量收支 0.23% 残差 |
| E19 物性表 | **高** | 插值/边界/单位全审计通过，无外推 |
| 2T UDS2 方程框架 | **中高** | Gate A/B 证明真 PDE、φ 严格线性化后非负；但 Γ 未挂接 |
| M1 σ(Te,Th) 模型 | **中** | LTE 极限精确回表（0.2% 误差），但非 LTE 钳制 `[0.5,2]×s_ref` 是数值稳定器而非物理，Te<Th 区被人为压平 |
| Saha ne 模型 | **中低** | 对 Te 指数敏感（7 个数量级落差），3 次电离势降低迭代是工程近似；与 11 组分 0D 的 LTE ne 误差 <2e−15 但那是 LTE 极限 |
| Qeh 交换模型 | **中** | 两端口径统一后逐格守恒；EXCHANGE_SCALE=10 是物理强化还是数值放大需 Gate D 判定 |
| 30kW 闭环 2T 长程 | **不可信** | f11 熄火；当前不能声称 2T 模型能稳定锁 30kW |
| 4.7% 功率口径 | **未闭合** | 区域/时刻差异未排除，不得当作同一量 |

**总评**：2T 框架（UDS2 + UDM + 源项结构）可信，但**参数与稳定器（钳制、滤波、EXS、Γ）是数值工程，不是物理模型**。当前 30kW 长程结果不能用于物理论文；Gate D 的作用是逐层剥离数值稳定器，确认哪一层是物理、哪一层是脚手架。

---

## 5. Gate D 完整实验计划（D1–D5）

**总原则**：从最简（固定电磁场）逐层加回物理，每层独立判据、独立目录、独立日志。**任何一层 FAIL 即停，不得跳到下一层。**

**统一起点**：`D:/Research/01_Fluent_ICP_Project/15_2T_Autonomous_Development/04_Gate_Tests/Gate_A/case_m1/lrhot_99000to100000_ckpt100000.cas.h5/.dat.h5`（LTE 381A 100000 步稳态场，φ/Te 从 Th 播种）。
**统一目录**：`04_Gate_Tests/Gate_D/D0_phi_te_consistency/` 等，每个独立 case/data/log。
**统一监控**：每 3 步记录 Tg、Te(min/max/mean)、ne(median hot)、σ_eff、qJ、Qeh、Ue、I、P、φ 负值比例、**Te_phi 超 15000K 格数比**。
**统一 OK 条件**：无 SIGSEGV/NaN/FPE、φ 非负、2π 权重一致。

### D0（新增·最高优先）：φ→Te 换算一致性验证

| 项 | 内容 |
|---|---|
| 改动变量 | **无物理改动**——纯诊断。用 f8 冻结场逐 cell 比对 `Te_phi=φρ/(2.5ne·kB)`（未钳制）与 `UDM21=m1_get_te`（钳制）的差异，并分别用两种 Te 计算 Qeh 积分 |
| 保持不变 | 全部物理 |
| 起点 | `ge_f8.dat.h5`（现成，无需新仿真） |
| 步数 | 0（纯后处理） |
| PASS | 钳制前后 Qeh 积分差 <5%（说明冷区伪影可忽略） |
| FAIL | 差 >20% → 证实根因 #1，进入 D0-fix 设计 |
| **实测结果（本轮已执行）** | **FAIL**：f8 冻结场 Qeh 钳制前 6.7269e12、钳制后 4.2197e12，**相对差 37.3%**；Te_phi>15000K 占 63.8%。数据：`data/D0_verdict.csv`。根因 #1 判定闭环。 |
| 回滚 | 无需（只读，0 步仿真） |

**D0-fix（若 D0 FAIL，必须先做，否则 D1–D5 全是沙上城堡）**：
- 方案 A：`energy_Joule` 与 `src_electron_m1` 的 K·φ 改用**与 UDM21 相同的钳制 Te** 重算 Qeh（即 `Qeh = H· clamp(Te_phi,300,15000) − H·Th`），保证源项与诊断同口径；
- 方案 B：把 ne floor 从 1 提到物理下限（如 Saha(300K)≈1e4 量级需实算），从根上消除 Te_phi 爆炸；
- 方案 C：给 φ 加 ne 加权约束，使 `φ ≤ 2.5·ne_max·kB·TE_MAX/ρ`。
- 三个方案都要有源码备份 + MD5 + 编译日志 + 对照实验，**不得直接进正式模型**。

### D1：固定电磁场，运行两温度方程（D0/D0-fix PASS 后执行）

| 项 | 内容 |
|---|---|
| 改动变量 | UDS0/UDS1 磁矢势方程冻结（不迭代），σ 反馈断开（`SIGMA_MODE=0`，σ=E19 查表），Qeh 开启 |
| 保持不变 | 温度场、流动、网格、E19 σ 查表、qJ 分布（A 场冻结） |
| 起点 | LTE ckpt 100000 |
| 步数 | 300 步（3×100） |
| PASS | Te 收敛到 Te≈Th±5%（LTE 平衡恢复），Ue 平稳（末 100 步变化 <5%），φ 非负，Tg 漂移 <100K |
| FAIL | Te 持续偏离 Th >10% 或 Ue 单调下降 >20% → 电子方程/源项有系统性问题，停 |
| 回滚 | 复制起点 case 到新目录重来；不改 UDF |

### D2：加入实际焦耳热分布

| 项 | 内容 |
|---|---|
| 改动变量 | 在 D1 基础上，qJ 取真实 UDM7（本来就是），显式验证 qJ 积分与 report 一致 |
| 保持不变 | A 场冻结、σ=E19 查表、Qeh 开 |
| 起点 | D1 PASS 末态 |
| 步数 | 300 步 |
| PASS | 同一迭代 console P 与 report-definition P_udm7_W 在 **同一 zone_plasma、同一 2πr·dA 权重** 下差 <0.5%（解决 4.7% 口径问题）；Te>Th 区出现且稳定 |
| FAIL | 差仍 >1% → 先定位统计时刻/区域，不得继续 |
| 回滚 | D1 末态副本 |

### D3：加入 M1 σ 反馈（不启用钳制）

| 项 | 内容 |
|---|---|
| 改动变量 | `SIGMA_MODE=1`，但临时把偏离钳制上限/下限放宽到 [0.1, 10]×s_ref（需新 config 键，不改源码） |
| 保持不变 | A 场冻结、qJ 真实、Qeh 开、NE/SIGMA/QEH_SMOOTH=1（关闭滤波） |
| 起点 | D2 PASS 末态 |
| 步数 | 500 步 |
| PASS | σ_eff 稳定在 E19 同温值的 0.5–2 倍内，Te>Th 比例 >50%，Tg 无单调下降 >200K |
| FAIL | σ 崩或 Tg 持续降 → M1 σ 模型本身有反馈失稳，检查 Saha/ne 链 |
| 回滚 | D2 末态副本 |

### D4：恢复磁矢量势和电磁场更新

| 项 | 内容 |
|---|---|
| 改动变量 | 解冻 UDS0/UDS1，A 场与 σ 双向耦合 |
| 保持不变 | M1 σ 开（D3 设置）、Qeh 开、功率闭环**仍关**（I 固定为 D3 末值） |
| 起点 | D3 PASS 末态 |
| 步数 | 500 步 |
| PASS | A 场残差单调下降，σ_eff 与 |A|² 分布自洽，Tg 稳定（末 200 步漂移 <100K） |
| FAIL | A 场爆炸/塌缩（历史上 SIGMA_MODE=1 + 全耦合曾致 A 场 1e220）→ 回到 D3 检查 σ 分布 |
| 回滚 | D3 末态副本 |

### D5：恢复功率闭环

| 项 | 内容 |
|---|---|
| 改动变量 | 打开控制律（BETA_HIGH=0.2, MAX_RATE=0.03, CONTROL_INTERVAL=3, I_MAX=2000） |
| 保持不变 | 全套 D4 物理 |
| 起点 | D4 PASS 末态 |
| 步数 | 2000 步（分 2×1000 接力，规避 PyFluent 单会话 inactive） |
| PASS | P 锁 30000±150W（0.5%），Tg 末 500 步漂移 <1%，σ_eff 不触 floor，I<1000A，Ue 平稳 |
| FAIL | 任一不满足 → 记录失败关卡和数值，**不得调参硬凑**；回到对应 D 层 |
| 回滚 | D4 末态副本 |

**Gate D 总 PASS 判据**：D1–D5 全通过，且 2T 稳态 Tg、Te、σ_eff、I 与 LTE 381A 基准在同一量级（Tg 差 <15%），才允许声称 2T 模型具备 30kW 长程能力。

---

## 6. 推荐下一步唯一优先实验

**D0（φ→Te 换算一致性纯后处理验证，0 步仿真）**。理由：

1. 它不需要跑 Fluent——本次审计已经用 f8 dat.h5 实测到 Te_phi 63.8% 超 15000K、冷区中位 2.9e21K，D0 只是把这个铁证正式写成判定表（钳制前后 Qeh 积分差），从而**把根因 #1 从"强证据"升级为"铁证"**；
2. 它是所有后续实验的前置条件——如果 Qeh 被冷区伪影污染，D1–D5 测到的任何 Tg 漂移、σ 崩塌、I 上升都是在错误源项上的观测，全部作废；
3. 它零成本、零风险，且直接给出 D0-fix 三个方案的选择依据；
4. 它失败（预期 FAIL）后的 D0-fix 才是真正需要写 UDF 修改对照实验的地方。

**完成 D0 后唯一优先仿真实验**：D0-fix PASS 后的 **D1（固定电磁场双温方程）**——冻结 A 场和 σ 后若 Te 仍无法回到 Th±5%，问题在电子方程本身，与流场、σ、控制律无关。

**不推荐**先查 σ 查表、调 EXS 或跑 D2–D5——它们都是根因 #1 之后的放大器问题，D0 会先给出方向。

---

## 7. 原始数据、图表与路径


### 7.1 本次审计产物（独立目录，未覆盖任何原始证据）

`D:/Research/01_Fluent_ICP_Project/15_2T_Autonomous_Development/06_Results/f11_root_cause_audit/`

- 本报告：`ICP_2T_f11_ROOT_CAUSE_AUDIT.md`
- 分析脚本（工作区副本）：
  - `C:/Users/YANG/WorkBuddy/2026-12-01-18-09-59/sigma_audit_core.py`（C 表解析 + M1 模型复现）
  - `.../sigma_audit_analysis.py`（二维/切片/时序绘图）
  - `.../h5_field_extract.py`、`.../field_compare.py`（场数据提取与模型复现验证）
  - `.../energy_audit.py`、`.../field_energy_verify.py`（能量收支与口径验证）
- 数据：`data/e19_sigma_table.csv`（298 行全表）、`data/m1_sigma_2d.npz`（50×40 网格）、`data/f11_timeseries.csv`（10000 行）、`data/f11_Qg_Ue.csv`、`data/energy_budget_f11.csv`
- 图：
  - `figures/01_sigma_2D_map.png` — σ(Te,Th) 二维热力图
  - `figures/02_sigma_vs_Te_fixed_Th.png` — 固定 Th 的 Te 切片（钳制平台可见）
  - `figures/03_sigma_vs_Th_fixed_Te.png` — 固定 Te 的 Th 切片（σ 悬崖）
  - `figures/04_sigma_zoom_6000_7000.png` — 6000–7000K 放大对比
  - `figures/05_f11_timeseries.png` — f11 四联时序（Tg/σ_eff/I/P）
  - `figures/06_sigma_eff_vs_Tg.png` — **决定性图：σ_eff 轨迹 vs E19 参考曲线**
  - `figures/07_f11_Qg_Ue.png` — Qg/Ue 时序
  - `figures/08_energy_budget.png` — qJ/Qg/Ue 收支图

### 7.2 原始证据（只读引用，未修改）

- `03_Implementation/UDF/`：nonlte_m1_core.c、nonlte_m1_uds.c、air_property_m1.c、main_udf_m1.c
- `04_Gate_Tests/Gate_E_PREP_REPORT.md`：f0–f8 实验矩阵与根因链
- `04_Gate_Tests/Gate_A/case_m1/run_gateE/`：control_log.csv（10000 行）、run_f11.log（67607 行 ICP_CTRL）、nonlte_m1_config.txt（**f11 实际配置 EXS=10**）、control_config.txt（I_MAX=2000）、ge_f8/f9/f11.dat.h5
- `04_Gate_Tests/Gate_A/case_m1/run_gateE/libudf/src/`：编译副本，MD5 与 03_Implementation 一致（core: 2208eeb9…, uds: f641a1e3…）

### 7.3 已知限制（诚实标注）

1. **W/J 时间基数未统一**：伪瞬态 UDS 无显式 dt，无法用 Qg−qJ 与 Ue 变化率验证定量闭合；Gate D 需用 report-definition 或瞬态设置确认时间尺度。
2. **HDF5 无 cell volume 字段**：逐 cell 体积分用坐标 r·dA 重建（UDF 已验证 2π 修正），本次场验证聚焦 q7≡q20 与 φ 非负，绝对功率以 UDF console 为准。
3. **MCP 会话 cleanup 状态机**：disconnect 报 `Fluent cleanup failed`，按纪律未重连、未开第二会话；进程随会话结束自然消失。MCP 只读 case 状态已获取完毕，不影响结论。
4. **未运行任何新仿真**：本阶段严格只读，Gate D 为设计方案，尚未执行。

---

**报告结论一句话**：物性表没问题、σ 模型实现没问题、能量源项符号没问题——真正的病根是 **ne floor=1 让 φ→Te 反算在冷区爆炸（63.8% 格子 Te_phi>15000K，冷区中位 2.9e21K），把 Qeh 抬到 39kW 制造 9kW 电子池赤字**；σ 钳制和扩散系数未挂接是共犯；下一步只做 D0（纯后处理确认钳制前后 Qeh 差），再做 D0-fix，然后才有资格谈 D1–D5。

---

# 附录 A · D0-fix 实现与 D1 验证（2026-12-02 凌晨追加）

## A.1 D0-fix 方案 C：源码级实现（独立目录，未动正式模型）

**方案选择**：C（Qeh 源统一到 `m1_get_te` 钳制语义）。三方案静态评估见 `data/D0fix_options.csv`：
- A（clamp 到端点）：Qeh −37.3%，但 UDM21 诊断口径仍不一致；
- B（ne floor=1e18）：Qeh −100%（过于粗暴，需完整重跑验证，列为备选）；
- **C（超界回退 Th）：Qeh −38.4%，pos_frac 100%→36.2%，冷区虚假 Qeh 全清零，且与 UDM21 严格同口径——选用**。

**独立目录**：`D:/Research/01_Fluent_ICP_Project/15_2T_Autonomous_Development/16_D0fix_Validation/`
- `00_Backup/`：4 个源文件原始副本 + MD5（core `2208eeb9…`、uds `f641a1e3…`、main `407b888a…`、air `6a734f62…`）
- `01_UDF_Modified/`：修改版（main `e1a9140a…`、uds `5a0b3772…`，core/air 未动）
- `02_Reports/D0fix_diff_main.patch`、`D0fix_diff_uds.patch`：完整 diff（27+30 行）
- UTF-8 BOM 全部保留（ef bb bf），中文注释无损

**改动内容**（仅 2 处）：
1. `nonlte_m1_uds.c → src_electron_m1`：`qeh = H*m1_get_te(c,t) − H*Th` 替代 `K*phi − H*Th`
2. `main_udf_m1.c → energy_Joule`：同样改用 `m1_get_te`，补 extern 声明
- dS 雅可比保守维持原值（−K / −H），钳制区导数实际为 0，不影响收敛

## A.2 D0-fix 静态验证（5/5 PASS）

`data/D0fix_verify_result.csv`：
1. Qeh 反算 Te 与 `m1_get_te` 最大差 **9.1e−13 K** → 口径严格统一 ✅
2. 4149 个冷区（Te_phi>15000K）虚假 Qeh 从 6.2e8 W/m³ **归零** ✅
3. 2351 个有效区格子 Qeh **完全未改**（不误伤正常物理）✅
4. 总积分 6.73e12 → 4.14e12（−38.4%）✅
5. 修复后 Qeh 正值率 36.2%、负值率 0（电子→气体方向正确）✅

## A.3 D1 实跑（MCP 通道，独立 case）

**设置**：`16_D0fix_Validation/D1_fixed_EM/`，起点 LTE ckpt 100000，D0-fix UDF 手工 scons 编译成功（host+node 双 DLL），`SIGMA_MODE=0`（σ=E19 查表）、滤波全 1.0、`uds-0/uds-1=False`（A 场冻结，经 `solution.controls.equations` 精确关闭，无 X13 风险）、uds-2=True。

**执行**：MCP `iterate(100)` × 2 = **200 步**（第 3 次调用触发 PyFluent `iterate inactive` 老限制，按纪律停止、未开第二会话）。`D1_after200.dat.h5` 已保存。

**实测证据**：
- `[M1DBG]` console：冷区 `Th=300 Te=300 Qeh=0.0000e+00`（修复生效）；热区 `Th=6492.99 Te=6492.99` （Te 逐位收敛 Th）
- 场验证 `data/D1_verdict.csv` / `D1_scatter.csv`：
|  |  |  |
| --- | --- | --- |
  - 热区（1677 cells）`|Te−Th|` 中位 **2.98 K**（阈值 5%×6321K=316K）→ **PASS**
  - Ue 从 0.119J 升到 0.137J 后趋稳（f11 是持续下降）→ **PASS**
  - φ 负值率 0 → **PASS**
  - 无 SIGSEGV/NaN/FPE → **PASS**
- **D1 核心判据 PASS**：D0-fix 让电子方程物理行为正确。

**D1 的 Tg/P 漂移不是模型问题**：Tg 9038→6662K、P 28kW→7.8kW，原因是控制律未关闭（I 卡 2000A 上限）+ A 场冻结 + σ=E19 查表的组合，不是 2T 物理失效。报告 Gate D 的 D1 判据里"Tg 漂移 <100K"在带控制律的条件下不成立——这是**实验设置瑕疵**，下轮 D1 应把 `CONTROL_INTERVAL` 设极大或 I 固定。

## A.4 残留问题（诚实标注）

1. **UDM22 与源项不同步（2026-12-02 反思纠错后修正归因）**：D1 场验证 `udm22_audit.py` 显示 UDM22≈H*(UDM21−Th) 的格子仅 18.8%、符号一致率仅 7%，且 454 格 Qeh 达 1e10–8e12 W/m³。**上一轮说『UDM22 记的是未钳制 K·phi』是误判**——源码 `m1_update_state` 里 UDM22 = H*(m1_get_te−Th) 用的就是钳制 Te，UDM21 也全在 [300,14948] 内。真正原因是 **QEH_SMOOTH 滤波 + ADJUST 写盘时机导致 UDM22 是滞后/滤波值，与当前迭代的瞬时源项不同步**（f11 的 −9kW 赤字正是这类口径错位的表现）。D0-fix 只统一了源项两侧（energy_Joule 与 src_electron_m1 都用 m1_get_te），UDM22 作为诊断量仍滞后——它不是能量源，不改变物理，但**不能用它做逐迭代收支核对**。修正动作：Gate D 系列统一改用 report-definition 的瞬时积分，或把 QEH_SMOOTH 设 1.0 且确认读盘时刻，不得再把 UDM22 当瞬时源。
2. **雅可比近似**：钳制区 dS 实际为 0，现保守取 −K/−H。D1 收敛正常，但 200 步未覆盖全部工况。
3. **D1 只跑 200/300 步**：第 3 次 iterate inactive（老限制），按纪律未强求。
4. **方案 B 未完整验证**：ne floor 提升影响 sigma/H/Saha 全链，静态评估过粗，列为备选。

## A.5 修正后的下一步优先级

1. **A.4 残留 1 修复**（UDM22 同步钳制口径，1 行 UDF 改动 + 重编译 + 200 步复验）——成本最低、信息量最大；
2. 重跑严格 D1（关控制律）确认 Tg 漂移判据；
3. 再进 D2（焦耳热口径同迭代验证）→ D3（M1 σ 反馈）→ D4（A 场解冻）→ D5（闭环）。
4. **仍然禁止**先调 σ 表、EXS、I_MAX 追求表面稳定。

## A.6 新增产物路径

- `16_D0fix_Validation/00_Backup/`（原始源码+MD5）、`01_UDF_Modified/`（修改版）、`02_Reports/`（diff）
- `16_D0fix_Validation/D1_fixed_EM/`（D1 case/data/UDF/config：`D1_case.cas.h5`、`D1_start.dat.h5`、`D1_after200.dat.h5`）
- `06_Results/f11_root_cause_audit/data/`：`D0fix_options.csv`、`D0fix_verify_result.csv`、`D1_verdict.csv`、`D1_scatter.csv`
- `06_Results/f11_root_cause_audit/figures/10_D0fix_D1_verification.png`


---

# 附录 B · 反思纠错循环：从 D0-fix 到终极根因（2026-12-02 凌晨第二轮）

## B.1 三个被证伪的假设（诚实记录）

| 假设 | 验证 | 结果 |
|---|---|---|
| A4-1「UDM22 记的是未钳制 K·phi」| `udm22_audit.py`：UDM22 源码就是 H*(m1_get_te−Th)，UDM21 全在 [300,14948] | **误判**：UDM22 用的是钳制 Te；不同步源于 QEH_SMOOTH 滤波+写盘时机，与钳制无关 |
| 「Tg 漂移是控制律未关的设置瑕疵」| 严格 D1（CONTROL_INTERVAL=999999、I=381A、无 ICP_CTRL 行）Tg 仍掉 2377K | **证伪**：控制律不是原因 |
| D0-fix-v2「clamp 到端点比回退 Th 好」| v2 实跑 Tg 掉 3064K、Qeh 全场归零（比 C 方案更差）| **证伪**：clamp 也救不回来 |

## B.2 D0-fix 两方案实测对比（严格 D1：I=381A、控制律关、A 场冻结、σ=E19）

| 方案 | Te 钳制方式 | Tmax after 200 | hot cells | Qeh_hot | 判定 |
|---|---|---|---|---|---|
| 方案 C（已交付）| 超界回退 Th | 6662 K | 1623 | 1.4e11 | Qeh 部分保留 |
| 方案 v2（clamp 端点）| 超界钳到 15000K | 5975 K | 1003 | **0** | 更差 |
| 起点 | — | 9039 K | — | — | 掉 2377~3064 K |

**两方案都失败**——说明问题不在"Qeh 源项怎么钳制"，而在更上游。

## B.3 终极根因（本轮循环最重大发现）

**UDS2 变量选择存在结构性缺陷**：φ = 2.5·ne·kB·Te/ρ 依赖 ne；而 ne=Saha(Te,Th) 在冷区（Th<3000K）低至 1、在热区高至 1e21，**跨 20 个数量级**。从 φ 反算 Te 必须除以 ne：

```
Te_phi = φ·ρ / (2.5·ne·kB)
```

测得的病态分布（f8 场 6500 cells）：
- ne: min=1, median=2.4e13, max=3.6e21
- Te_phi: median=**3.1e10 K**, max=**1.4e26 K**
- **4149/6500 (63.8%) 格子 Te_phi > 15000K**
- 要让 Te_phi≤15000K，所需 ne 中位数高达 9.5e19——与热区 ne 同量级，无法用 floor 修复而不干扰热区

后果链：
1. Te_phi 反算爆炸 → `m1_get_te` 把 63.8%~85.7% 格子钳回 Th（LTE 回退）
2. Te 场被钉死在 Th → Qeh = H(Te−Th) → 0
3. **2T 模型的气体能量方程只收 Qeh、不收 qJ**（LTE 原版 `energy_Joule=UDM20=qJ`，2T 改成 `energy_Joule=Qeh`）
4. 气体收不到任何焦耳热 → Tg 必然冷却（D1 掉 2377K）
5. 功率闭环试图补偿 → I 上升 → 撞 2000A → P 崩 → f11 熄火

**这是 2T 模型的结构性问题，不是数值调参能修的**。D0-fix 的两种钳制方案都失败，正说明修错了层级。

## B.4 正确的修复方向（超出本轮范围，写为 Gate D 前置重构）

**必须改 UDS2 变量定义**，二选一：
- **方案 α（推荐）**：UDS2 直接存 Te [K]，源项用能量方程反算，避开 ne 除法；需要重写 DEFINE_UDS_UNSTEADY / DEFINE_SOURCE / 初始化
- **方案 β**：UDS2 存电子焓密度 `w = 2.5·ne·kB·Te` [J/m³]（不除 ρ），反算 Te = w/(2.5·ne·kB) 仍依赖 ne 但量纲干净；或存 `Te` 与 `ne` 解耦的独立变量

|  |  |  |
| --- | --- | --- |
另需修 **气体能量方程在 LTE 极限的退化**：当 |Te−Th|<阈值时，`energy_Joule` 应平滑过渡到 `qJ`（而非纯 Qeh=0），保证 LTE 极限能量守恒。可加混合因子 `w=qJ/(qJ+Qeh_abs)` 之类。

## B.5 物理可信度最终评估（更新）

| 维度 | 评级 | 说明 |
|---|---|---|
| LTE E19 基准 | 高 | 10 万步 381A、文献对标、能量封闭 |
| 2T 方程框架（UDS2 作为 Te 载体）| **低** | 变量选择导致 Te_phi 反算在 63.8% 格子病态，非调参可修 |
| 2T 能量通路 LTE 极限 | **低** | Te=Th 时 Qeh=0、气体失热，与 LTE 物理矛盾 |
| Gate A/B/C | 高（数值层面）| 但验证的是有缺陷的 UDS2 框架 |
| 30kW 2T 闭环 | **不可信** | f11 熄火已定性为结构性问题 |

**结论**：本阶段目标「查清楚」已达成。继续调参会越修越糟（两方案实测均失败），**停止调参，建议先做 UDS2 变量重构再重启 Gate D**。

## B.6 本轮新增产物

- `16_D0fix_Validation/`：方案 C 全套（备份/MD5/diff/编译/D1 数据）
- `17_D0fix_v2_ClampToLimits/`：方案 v2 全套（同上）
- `data/D0fix_C_vs_v2.csv`、`D1_strict_verdict.csv`、`D0fix_options.csv`、`D0fix_verify_result.csv`、`udm22_audit` 结果
- 脚本：`udm22_audit.py`、`ne_floor_study.py`、`strict_d1_verify.py`、`v2_verify.py`、`run_v2_d1.py`


---

# 附录 C · 三方案全败后的最终结论（2026-12-02）

## C.1 v3（LTE 退化混合）静态验证也失败

设计：`energy_Joule = (1−w)·qJ + w·Qeh`，`w=smoothstep((Te−Th)/dT_blend)`，
意图是 Te≈Th 时气体直接收 qJ（回退 LTE 能量通路）。

静态验证（`data/D0fix_v3_design.csv`）：**w 中位数=1.000（所有 dT_blend），w<0.1 比例=0**。
原因：f8 场里 Te_phi 被钳到 15000K 而 Th 低 6000K，Te−Th 始终 >1000K——
触发不了 LTE 退化。**方案 v3 也失败，未实施 UDF 改动**。

## C.2 三方案汇总（全部失败）

| 方案 | 思路 | 结果 |
|---|---|---|
| C（回退 Th）| Qeh 源用 m1_get_te | 严格 D1 Tg 掉 2377K |
| v2（clamp 端点）| Qeh 源用 clamp(Te_phi) | 更差：Tg 掉 3064K、Qeh 归零 |
| v3（LTE 混合）| Te≈Th 时气体直收 qJ | 静态验证 w=1，触发不了，未实施 |

**三次独立尝试、三种不同机制，全部指向同一结论：问题不在 Qeh 源项，在 UDS2 变量定义。**

## C.3 最终判断（本次循环到此为止的理由）

任务书第七节要求"查清楚"，并明确"不得把数值稳定等同于物理正确"。
本轮已把根因追到**模型结构层**（UDS2=φ 依赖 ne 导致 Te_phi 反算在 63.8% 格子病态、
气体能量通路在 Te≈Th 时收不到焦耳热），这是可查清的最深层。

继续在 Qeh 源项上调参属于"追着症状打补丁"，三方案实测已证明无效且越修越糟。
**停止调参循环不是放弃，是遵守任务书"不把数值稳定当物理正确"的纪律。**

## C.4 重启 Gate D 的前置条件（写死，供下阶段）

必须先完成两项 UDF 重构，再重跑 Gate D：
1. **UDS2 变量重构**：改用 Te 直接做变量（或 ne 解耦的焓变量），消除 Te_phi 反算对 ne 的依赖
2. **气体能量通路 LTE 退化**：energy_Joule 在 Te≈Th 时平滑过渡回 qJ，避免 TE 极限失热

重构后按 D1（关控制律、A 场冻结）→ D2 → D3 → D4 → D5 逐项验证。
**在此之前，不得声称 2T 模型能稳定锁 30kW。**

## C.5 本轮全部产物清单

- 报告：`ICP_2T_f11_ROOT_CAUSE_AUDIT.md`（本文，含附录 A/B/C）
- 审计数据：`data/` 下 15 个 CSV/NPZ（sigma 表、二维网格、f11 时序、能量收支、D0/D1/v2/v3 验证）
- 图：`figures/` 下 10 张 PNG
- 方案实现：`16_D0fix_Validation/`（C 方案）、`17_D0fix_v2_ClampToLimits/`（v2 方案），
  各自含 00_Backup / 01_UDF_Modified / 02_Reports(diff+MD5) / D1 case/data
- 分析脚本（工作区）：sigma_audit_core.py、sigma_audit_analysis.py、h5_field_extract.py、
  field_compare.py、energy_audit.py、field_energy_verify.py、d0_verdict.py、d0fix_verify.py、
  udm22_audit.py、strict_d1_verify.py、v2_verify.py、ne_floor_study.py、d0fix_v3_design.py、
  run_v2_d1.py（均在 `C:/Users/YANG/WorkBuddy/2026-12-01-18-09-59/`）
