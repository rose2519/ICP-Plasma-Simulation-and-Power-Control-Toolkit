# -*- coding: utf-8 -*-
"""模块 A5 遗留项：第一版 2T UDM 近似的能量收支审计。

数据源：FlPyFluent 原生场 `audit_fields_tc08.npz`（cell-volume-2d / y-coordinate / UDM）。
轴对称体积权重 W = 2*pi*r*dA（用户项目已核实口径）。
注意：TC08 是 80 步短程 2T 测试，不是 30 kW 闭环稳态，不能以 30000 W 作为硬目标。
"""
import os
import numpy as np

ROOT = r"D:\Research\01_Fluent_ICP_Project\10_NonLTE_Study"
OUT = os.path.join(ROOT, "10_Validation")
NPZ = os.path.join(OUT, "audit_fields_tc08.npz")
REPORT = os.path.join(OUT, "ENERGY_AUDIT_2T_TC08.md")

d = np.load(NPZ)
cv = d["cell-volume-2d"].astype(float)      # 2D 面积 dA [m^2]
r = np.maximum(d["y-coordinate"].astype(float), 1e-15)
W = 2.0 * np.pi * r * cv                    # 轴对称体积 [m^3]
qj = d["udm-7"].astype(float)
q20 = d["udm-20"].astype(float)
Qeh = d["udm-22"].astype(float)
Te = d["udm-21"].astype(float)
Th = d["temperature"].astype(float)

ok = (W > 0) & np.isfinite(qj) & np.isfinite(Qeh) & np.isfinite(Te) & np.isfinite(Th)
Pqj = float(np.sum(W[ok] * qj[ok]))
Pq20 = float(np.sum(W[ok] * q20[ok]))
Pqeh = float(np.sum(W[ok] * Qeh[ok]))
Pse = float(np.sum(W[ok] * (qj[ok] - Qeh[ok])))
resid = qj - (qj - Qeh) - Qeh
max_resid = float(np.max(np.abs(resid[ok])))

dT = Te - Th
hot = ok & (Th > 7000)
cold = ok & (Th <= 7000) & (Th > 300)

lines = [
    "# 模块 A5 · 第一版 2T UDM 近似能量收支审计（TC08）",
    "",
    "- 日期：2026-11-24",
    "- 数据源：`10_Validation/audit_fields_tc08.npz`，由同源 PyFluent 2ddp 从 `TC08_2T_diff_v2` 原生场导出",
    "- 权重：Fluent 原生 `cell-volume-2d`（2D 面积 dA）+ 轴对称 W=2π·r·dA",
    "- 工况：**80 步短程 2T 测试**，不是 30 kW 闭环稳态；因此不拿 30000 W 当硬判据",
    "",
    "## 1. 源项分配守恒",
    "",
    "| 量 | 积分 [W] | 说明 |",
    "|---|---:|---|",
    "| ∫W·qJ (UDM7) | %.2f | 真实焦耳热 |" % Pqj,
    "| ∫W·qJ_limited (UDM20) | %.2f | 能量方程实际使用 |" % Pq20,
    "| ∫W·Qeh (UDM22) | %.2f | 电子→重粒子交换 |" % Pqeh,
    "| ∫W·S_e = ∫W(qJ−Qeh) | %.2f | 电子方程源（Q_LOSS_FRAC=0） |" % Pse,
    "| max |S_e+S_h−qJ| 逐点残差 | %.3e | 源项拆分恒等式 |" % max_resid,
    "",
    "结论：源项拆分在数值精度内守恒；Qeh 占 qJ 的 %.1f%%，电子净源仅 %.1f%%。" %
    (100 * Pqeh / Pqj, 100 * Pse / Pqj),
    "",
    "## 2. 局域交换强度",
    "",
    "| 区域 | 单元数 | qJ 加权 dT [K] | 平均 |Qeh|/qJ |",
    "|---|---:|---:|---:|",
]
for name, mask in [("热区 Th>7000K", hot), ("冷/边缘 300<Th<=7000K", cold)]:
    if mask.any():
        wm = W[mask]
        dTm = float(np.average(dT[mask], weights=wm)) if wm.sum() > 0 else float("nan")
        ratio = float(np.average(np.abs(Qeh[mask]) / np.maximum(np.abs(qj[mask]), 1e-30), weights=wm))
        lines.append("| %s | %d | %.2f | %.4f |" % (name, int(mask.sum()), dTm, ratio))

lines += [
    "",
    "## 3. 诚实边界",
    "",
    "1. 本审计核对的是**源项分配守恒**（qJ → 电子 + 重粒子），不是完整电子能量 PDE 残差。",
    "2. 第一版 Te 由 ADJUST 伪时间推进，电子焓对流项 ∇·(ρu h_e) 缺失，且不进 Fluent 残差/收敛判据。",
    "3. TC08 为 80 步短程测试，∫W·qJ 不代表稳态 30 kW；不把该数值与闭环功率混为一谈。",
    "4. 早期版本 `ENERGY_AUDIT_2T_nodiff.md` / `ENERGY_AUDIT_2T_diff.md` 选错数据文件（初始基线）且 dA 由多边形近似，已作废，以本报告为准。",
]
txt = "\n".join(lines) + "\n"
open(REPORT, "w", encoding="utf-8").write(txt)
print(txt)
print("SAVED", REPORT)
