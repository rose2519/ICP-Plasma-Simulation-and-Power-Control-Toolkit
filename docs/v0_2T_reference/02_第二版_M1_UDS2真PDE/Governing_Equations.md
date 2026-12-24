# 2T 双温度模型控制方程（第二阶段）

- 日期：2026-11-27
- 本文件给出第二阶段采用的方程、变量、单位、符号和闭合关系。
- 模型等级：**M1 简化闭合 2T**（适用于 0.1 atm、约 1.7 MHz、30 kW 空气 ICP）；M0 为仅用于 Gate B/C 的诊断级模型。

---

## 1. 变量定义

| 符号 | 含义 | 单位 | 来源 |
|---|---|---|---|
| Th ≡ T | 重粒子温度（Fluent Temperature） | K | Fluent Energy 方程 |
| Te | 电子温度（待建 UDS2） | K | 电子能量方程 |
| ne | 电子数密度 | m⁻³ | 广义 Saha / 0D 化学查表 |
| nh | 重粒子数密度 | m⁻³ | p/(kB·Th) |
| ρ | 混合质量密度 | kg/m³ | LTE air_density UDF（保留） |
| u | 气体/重粒子速度 | m/s | Fluent Flow |
| σ | 电导率 | S/m | Frost/LRK，非 σ_LTE(Te) |
| k_e | 电子热导率 | W/(m·K) | 动理论近似 |
| q_J | 焦耳热体积功率密度 | W/m³ | 0.5·ω²·σ·|A|²（UDM7） |
| Q_eh | 电子→重粒子弹性交换 | W/m³ | Landau/Burm |
| S_inel | 电子非弹性损失 | W/m³ | 电离/激发源 |
| S_rad,e | 电子线辐射损失 | W/m³ | M1 暂取 0，明确标注 |
| S_chem,h | 重粒子化学焓源 | W/m³ | 解离/复合焓，M1 诊断项 |

---

## 2. 电磁耦合（保持 LTE 已验证框架）

采用磁矢量势 A = (0, 0, Aθ) 的 2D 轴对称形式，沿用现有 UDS0/UDS1 求解器和冻结设置：

\[
\nabla^2 \mathbf{A} - \frac{\mathbf{A}}{r^2} = -\mu_0 \mathbf{J}_{coil} + \mu_0 \sigma(-i\omega \mathbf{A})
\]

实算中仍以现有两个 UDS 方程、场缩放和闭环控制器实现。唯一变化是 UDM0 从 LTE 表 σ_LTE(Th) 改为非平衡闭合 σ(Te, Th, ne, x_s)。

焦耳热：

\[
q_J = \frac{1}{2}\omega^2 \sigma \left(A_r^2 + A_z^2\right)
\]

对应 UDM7 真值；UDM20 仅保留为数值限幅诊断，不进入正式能量审计判据。

---

## 3. 电子能量方程（核心新增）

采用电子内能密度 \(u_e=\frac{3}{2}n_e k_B T_e\) 与电子焓密度 \(h_e=\frac{5}{2}n_e k_B T_e\)：

\[
\boxed{
\frac{\partial}{\partial t}\left(\frac{3}{2}n_e k_B T_e\right)
+
\nabla\cdot\left(\mathbf{u}\,\frac{5}{2}n_e k_B T_e\right)
=
\nabla\cdot\left(k_e\nabla T_e\right)
+
q_J
-
Q_{eh}
-
S_{inel}
-
S_{rad,e}
}
\]

符号约定：

- q_J ＞0：焦耳热全部先沉积到电子；
- Q_eh ＞0：电子失去、重粒子获得；
- S_inel ＞0：电子因电离/激发失去；
- S_rad,e ＞0：电子因辐射失去；M1 中取 0 并在报告中列为模型限制。

### 3.1 Fluent UDS2 实现方式

选求解变量为电子焓/混合质量：

\[
\phi=\frac{(5/2)n_e k_B T_e}{\rho}\quad[\mathrm{J/kg}]
\]

Fluent 通用 UDS 形式为

\[
\frac{\partial(\rho\phi)}{\partial t}
+
\nabla\cdot(\rho\mathbf{u}\phi-\Gamma\nabla\phi)=S_\phi
\]

默认质量通量 \(\rho\mathbf{u}\phi\) 正好等于所需电子焓通量 \((5/2)n_e k_B T_e\mathbf{u}\)，且天然满足无散条件。只需覆盖瞬态、扩散和源项：

| 项 | 实现 | 系数/返回值 |
|---|---|---|
| 瞬态 | DEFINE_UDS_UNSTEADY | 因 \(u_e=(3/5)\rho\phi\)，`*apu = -0.6·ρ·V`，`*su = +0.6·ρ·V·φ_old`（原 1.5ne kB 系数已证伪） |
| 对流 | 默认 mass flow rate | ρuφ = 2.5 ne kB Te u（无散） |
| 扩散 | DEFINE_DIFFUSIVITY | Γ = k_e·2ρ/(5 ne kB)，使 Γ∇φ = k_e∇Te |
| 源项 | DEFINE_SOURCE | S = q_J − Q_eh − S_inel − S_rad,e；`dS[eqn] = -H·2ρ/(5ne kB)`（对 φ 线性化） |

Te 由 \(\phi\) 反算：\(T_e=\phi\rho/(2.5 n_e k_B)\)，ne 取上一迭代 UDM23；稳态无滞后。稳态时瞬态系数归零，因此伪热容只影响收敛速度，不改变稳态解。

严格链式法则中 \(A=\phi/T_e\) 随 ne、ρ 变化，\(\nabla T_e=A^{-1}\nabla\phi-\phi A^{-2}\nabla A\)；当前实现忽略第二项，列为 M1 变量变换近似，需由 Gate B 均匀 ne/ρ 测试和 Gate D/E 敏感性评估。

---

## 4. 重粒子能量方程

Fluent 原生 Energy 方程保留为 Th（重粒子）方程，但把原 LTE 的 raw Joule 源替换为交换与化学焓源：

\[
\frac{\partial(\rho h_h)}{\partial t}
+
\nabla\cdot(\rho\mathbf{u} h_h)
=
\nabla\cdot(k_h\nabla T_h)
+
Q_{eh}
\]

- \(Q_{eh}\) 与电子方程中的 −Q_eh 大小相等、符号相反，是内部转移，不能重复作为外部输入。
- 原始 q_J 不再直接进入重粒子方程，避免重复加热。
- M1 中 \(S_{chem,h}=0\)。Sinel 作为电子系统外部汇单独审计，不再自动加到重粒子源（原实现已修正）。
- Fluent 设置保持 `pressure_work=false`、`kinetic_energy=false`、`viscous_dissipation=false`，与 LTE 基准一致。

---

## 5. 电子—重粒子弹性交换 Q_eh

采用 Landau/Burm 形式：

\[
Q_{eh}=3 n_e \frac{m_e}{m_h} k_B (T_e-T_h)(\nu_{ei}+\nu_{en})
\]

等价写法：

\[
Q_{eh}=3 n_e \frac{m_e}{m_h} k_B T_e\left(1-\Theta\right)(n_e k_{ei}+n_h k_{ea}),\quad \Theta=\frac{T_h}{T_e}
\]

碰撞频率：

\[
\nu_{ei}=2.91\times10^{-6}\,
\frac{n_e[\mathrm{cm^{-3}}]\ln\Lambda}{T_e[\mathrm{eV}]^{3/2}}
\quad[\mathrm{s^{-1}}]
\]

\[
\nu_{en}=n_h\,\sigma_{en}\,v_{th,e},\qquad
v_{th,e}=\sqrt{\frac{8k_B T_e}{\pi m_e}}
\]

\[
\ln\Lambda=
23-\ln\left(\frac{\sqrt{n_e[\mathrm{cm^{-3}}]}}{T_e[\mathrm{eV}]}\right),
\quad \ln\Lambda\ge 2
\]

关键修正（相对旧 UDF）：\(n_h=p/(k_B T_h)\)，不再用 Te 代替 Th 求中性数密度。

隐式线性化：

\[
\frac{\partial Q_{eh}}{\partial T_e}
=
H + (T_e-T_h)\frac{\partial H}{\partial T_e},
\qquad H=3 n_e\frac{m_e}{m_h}k_B(\nu_{ei}+\nu_{en})
\]

M1 中实现取 dS/dTe = −H（忽略 H 的弱对数/幂次导数），并通过小松弛与残差监控验证稳定性。

---

## 6. 电子热导率

\[
k_e=\frac{5}{2}n_e k_B
\frac{k_B T_e}{m_e}
\frac{1}{\nu_{ei}+\nu_{en}}
\]

单位 W/(m·K)。这是自由电子动理论近似，不含 Chapman–Enskog 高阶修正；在高温近完全电离区与 Spitzer 极限同量级，在低温弱电离区依赖截面假设，必须在不确定性分析中说明。

---

## 7. 电子密度闭合

采用修正 Saha（广义质量作用定律）的代数闭合：

\[
n_e=\frac{-S+\sqrt{S^2+4S n_h}}{2}
\]

\[
S=
2\frac{Z_{r+1}(T_e)}{Z_r(T_e)}
\left(\frac{2\pi m_e k_B T_e}{h^2}\right)^{3/2}
\exp\left[-\frac{\chi-\Delta\chi}{k_B T_e}\right]
\]

\[
\Delta\chi=\frac{(r+1)e^2}{4\pi\epsilon_0\lambda_D},\qquad
\lambda_D=\left[\frac{\epsilon_0 k_B T_e}{e^2 n_e(1+T_e/T_h)}\right]^{1/2}
\]

- M1 取 r=1、有效电离能 χ≈14 eV、统计权重比约 2，代表空气有效单原子近似。
- Δχ 用 2–3 次定点迭代更新；若迭代不收敛，退回 Δχ=0 并记录。
- 更精细的 11 组分 0D 原型已存在（`17_Chemistry_Model\SPECIES_11_0D_REPORT.md`），可作为后续 M2 升级路径；M1 不声称完整化学非平衡。
- **修正旧 bug**：中性数密度用 Th，不用 Te。

---

## 8. 电导率闭合（Frost/LRK）

\[
\sigma_{en}=\frac{n_e e^2}{m_e\nu_{en}},\qquad
\sigma_{ei}=\frac{n_e e^2}{m_e\nu_{ei}}
\]

\[
\frac{1}{\sigma}=\frac{1}{\sigma_{en}}+\frac{1}{\sigma_{ei}}
\]

其中

\[
\nu_{en}=\sum_j n_j Q_{en,j}\,v_{th,e}
\]

- O₂ 截面 \(Q_{en,O_2}=5.0326598\times10^{-20}\,\mathrm{m^2}\)（MDPI Appl. Sci. 2023, DOI 10.3390/app132011282，2000–4000 K Frost 函数）。
- 默认组分权重 \(X_{N_2}/X_{O_2}/X_N/X_O=0.74/0.20/0.03/0.03\)，和为 1；原 0.79+0.21+0.05+0.05=1.10 已修正。
- N₂/N/O 截面取 \(1.0\times10^{-19}\,\mathrm{m^2}\)，这是 C 级【工程假设】不是文献值；×0.5–×2 敏感性显示低温 σ 可变化约 2–4 倍，高温影响小于 2%。
- 完全电离极限自动趋近 Spitzer：\(\sigma\propto T_e^{3/2}\)。
- 低温打底 1 S/m 仅作为数值下限，必须在报告中标注启用区域。

---

## 9. 非弹性损失（M1 可关闭，M1b 启用）

电子碰撞电离的净电子能量损失：

\[
S_{inel}=\sum_s \omega_s^{ion} E_{ion,s}
\]

以 N、O 为例：

\[
\omega_N^{ion}=k_N(T_e)n_e n_N,\quad
k_N=1.1\times10^{32}T_e^{-3.14}\exp(-1.69\times10^5/T_e)
\ [\mathrm{cm^3/(mol\cdot s)}]
\]

\[
\omega_O^{ion}=k_O(T_e)n_e n_O,\quad
k_O=3.6\times10^{31}T_e^{-2.91}\exp(-1.58\times10^5/T_e)
\]

E_N≈14.534 eV，E_O≈13.618 eV。速率常数由 cm³/(mol·s) 转 SI 时除以 NA×10⁶。

M1 中 Sinel 视为电子系统外部汇（电离/激发能离开电子能量方程），不加入重粒子源；总能量审计必须单列该项。若未来改为复合回收，需另设净复合项并在两方程间抵消，不得两边都算。

---

## 10. 初始条件与边界条件

### 10.1 初始条件

- Th：从 LTE 30 kW 稳态场初始化（复制 case/data）。
- Te：初值 \(T_e=T_h\)，再按非平衡预期做小扰动测试；禁止直接把 Te 设为 Th 的函数后称为 2T 解。
- ne、σ、Qeh：由当前 Te/Th 代数计算，写入 UDM 诊断。

### 10.2 边界条件（UDS2）

| 边界 | 条件 | 理由 |
|---|---|---|
| 壁面 | 电子热通量 0（绝热）或按 sheath 热通量模型另建 | M1 先用 0，明确列为限制 |
| 入口 | Te = 300 K（冷进气） | 与 Th 入口一致 |
| 出口 | 零扩散通量（outflow） | 避免电子能量反射 |
| 轴对称轴 | 对称 | 与 LTE 一致 |

UDS2 初值必须显式写 `C_UDSI(c,t,2)`，不能只写 UDM21。

---

## 11. 能量审计公式

轴对称体积权重 W = 2πr·dA（Fluent `cell-volume-2d` 是面积不是体积）。

电子方程积分：

\[
P_J^{e}=\int_W q_J\,dV,\quad
P_{eh}^{e}=-\int_W Q_{eh}\,dV,\quad
P_{inel}^{e}=-\int_W S_{inel}\,dV
\]

重粒子方程积分：

\[
P_{eh}^{h}=+\int_W Q_{eh}\,dV
\]

闭合判据：

\[
P_J^{e}+P_{eh}^{e}+P_{inel}^{e}+P_{cond}^{e}+P_{conv}^{e}\approx 0
\]

\[
P_{eh}^{e}+P_{eh}^{h}=0
\]

全系统（M1）：

\[
P_{deposited}=P_J^{e}=P_{heat}^{h}+P_{rad}+P_{inel}+P_{storage}
\]

其中 \(P_{inel}=\int_W S_{inel}\,dV\) 为电子系统外部汇；\(Q_{eh}\) 为内部转移，不得重复计入外部输入。
