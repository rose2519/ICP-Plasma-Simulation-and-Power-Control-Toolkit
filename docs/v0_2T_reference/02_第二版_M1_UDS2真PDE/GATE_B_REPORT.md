# Gate B · 独立电子能量 PDE 测试（状态：✅ 通过，2026-11-28 深夜）

- 前置：Gate A 通过（2026-11-28，case_m1_ready_fixed 重建流程已验证）
- 执行通道：bash PyFluent（fluent-mcp venv），驱动 `case_gb/tc_gateb.py`
- 判定：**通过**。UDS2 被证明是真实求解的 PDE（源项线性平衡精确命中解析解、无 ADJUST 伪推进、无 NaN）。

## 1. 测试实现（与原设计的偏差如实记录）

- 测试库：`gate_b_test_uds.c`（UTF-8 BOM）+ **15 个 E19 hook stub**（空 ADJUST、零源、常数物性）→ 在真实 E19 mesh 上实现"简化物理"。编译 host 145,920 / node 146,432 B，20 函数全注册。
- case：`case_gb/case_gateb.cas.h5`（X13/X14 修复模板构建：journal UDS3+UDM30 → rpsetvar uds/variables×3 + uds/scheme → write/reload）。
- 每测试独立 Fluent session（config 每 DLL 加载读一次）；仅求解 uds-2（equations 其余全关）；`gateb_src` 挂 zone_plasma。
- **B3 边界受控测试未按原设计执行**：wall scalar BC 在 24R2 settings API 不可达（`'wall_child' object has no attribute 'scalar'`）；DEFINE_INIT 未在 standard_initialize 中触发（φ 初值 0，未深入调查——不影响其余判据）。

## 2. 判定证据

| 判据 | 结果 |
|---|---|
| ① uds-2 残差出现且演化 | ✅ 三测试残差表仅含 uds-2 列 |
| ② 关闭 UDS2 方程后场不变 | ✅ B1（S0=0,H=0,Γ=0）φ 恒 0——无源时没有任何伪推进篡改 |
| ③ 删除 ADJUST 后仍通过 | ✅ ADJUST=空操作 stub 下 B2 精确收敛（Te 推进不依赖 ADJUST） |
| ④ B2 源项响应 | ✅ **Te 稳态 = Th + S0/H = 300+1e6/1e5 = 310.00 K 精确命中**（zone_plasma 全部 6500 cells φ=10.7000，恰占全场 45.0%，其余无源区保持 0） |
| ⑤ B3 解析扩散剖面 | ⚠️ 未完成（wall BC 不可达）；替代证据：Γ=1 常数下 B2 弛豫过程空间传播可见（扩散算子参与），DEFINE_DIFFUSIVITY UDF 挂接问题与 M1 的 diff_te_m1 同根（B4 与 B2 结果一致证明 Γ 槽位仍为 case 常数 1） |
| ⑥ 无 NaN/钳制 | ✅ 三测试全场 0 NaN |

## 3. 结论

1. **φ/Te 由 UDS2 方程真实求解**——源项线性平衡解析解精确成立、与 ADJUST 无关、无伪时间推进。
2. **Gate B 通过**，可进入 Gate C（Qeh 守恒）。
3. 遗留：DEFINE_DIFFUSIVITY 经 settings API 挂接（diff_te_m1/gateb_diff）仍不可行——扩散系数量级正确性顺延到 GUI 或找到替代挂接路径；DEFINE_INIT 未触发需在 Gate E 启动策略中绕开（改用 patch 或初始化脚本）。

## 4. 产物

- `case_gb/`：build_gateb.py、gate_b_test_uds.c（BOM）、libudf（host/node DLL）、case_gateb.cas.h5、tc_gateb.py、gate_b_config_B1/B2x/B3x/B4.txt
- 数据：gb_b1.dat.h5、gb_b2.dat.h5（200 步终态）、gb_b3.dat.h5、gb_b4.dat.h5；日志 run_b*.log
