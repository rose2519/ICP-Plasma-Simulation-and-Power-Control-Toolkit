# ICP 项目 · UDF 编写与 Fluent 运行踩坑笔记

> 历史版本记录。仅适用于文中对应的试验。当前配置与续算入口见[项目状态](CURRENT_STATUS.md)。

> 整理自 2026-11-10~11 通宵实验（Stage3~Stage6，25 组仿真 + 监控注入）+ 历史积累。
> 每一条都真金白银踩过，附验证/解法。位置：`01_Fluent_ICP_Project\`（长期参考）。

---

## 一、UDF 编写坑

### 1. 编码：中文注释的编译失败真凶 ⭐⭐⭐
- **症状**：MSVC 报 C4819/C2001，看起来像语法错误，实为编码。
- **根因**：MSVC 默认按 GBK/CP936 解析**无 BOM** 文件；`UTF-8 无 BOM + 中文注释` 必炸。
- **解法**：存成 **UTF-8 with BOM** 或 **GBK**。两者都能带中文正常编译。
- **注意**：很多工具（Write 命令、脚本）默认输出无 BOM，写完必须补 BOM：
  `printf '\xef\xbb\xbf' | cat - file > tmp && mv tmp file`
- **教训**：编译失败别删中文注释（中文必须保留），先查编码。grep 这类工具把 GBK 文件当 binary，用 `iconv -f GBK -t UTF-8` 转看。

### 2. DEFINE_SOURCE 的物理限制 ⭐⭐⭐
- 交叉耦合项（如 `±μσω·A` 交叉导数）**写不进 DEFINE_SOURCE**——source 是每单元标量，没有张量接口。
- `dS[eqn]` 只能放**对角自导数**（∂S/∂φ 本单元），替代不了 UDS 求解器设置里的缩放/松弛。
- `dS>0` 会使隐式求解不稳定 → 必须强制置 0（代码里要显式钳位）。
- 实测：对角 dS 生效但**替代不了 UDS 缩放**（关缩放照样热爆炸）。

### 3. config 解析的隐藏钳制（改了白改）⭐⭐⭐
- UDF 读 config 后有**后处理钳制**，例如 `if (max_down_rate < max_rate) max_down_rate = max_rate;`
  → 只在 config 写 `MAX_DOWN_RATE=0.10` 而不写 `MAX_RATE`，会被默认值悄悄提回去。
- **自适应 β 覆盖**：`BETA_MODE=1` 时 β 走公式 `1/(√(Pt/Pc)+1)`，**BETA_HIGH/BETA_LOW 完全不被读取**——改这俩键 = 打空气。
- **通用教训**：改 config 参数前，先读 UDF 的「config 解析段 + 后处理钳制段 + 该变量所有赋值点」，确认改动真的到达生效路径。**验证标志：多组参数结果完全相同 = 配置没生效**。

### 4. 用 Python 生成 UDF 源码
- 字节级模板替换时，中文注释用 `def cn(s): return s.encode('GBK')` 处理，别让 Python 默认编码偷袭。
- 生成脚本要带断言（数 DEFINE_SOURCE 数量、dS 保护数），防止替换失败静默出错。
- 改 UDF 前**先备份**（`.bak` + md5），编译失败可一键回退。

### 5. 多重保护逻辑互相掩盖
- 温控降额/强制砍电流/场缩放/Q 限幅/电流限幅同时存在——出问题时**不知道谁触发的**。
- 解法：把每个保护的状态量记进每步日志（`derate_ratio`、`field_scale`、`q_active`、`P_set_W`、`beta`），事后逐列排查。本次靠这个才定位「温控从未触发、场缩放没参与、真凶在比例律增益」。

### 6. 监控日志要实时
- `fopen → fprintf → fclose` **每迭代**重开重关（fwrite 常驻句柄不 flush 会滞后缓冲），才能被 `Get-Content -Wait` 实时 tail。

---

## 二、运行 Fluent 坑

### 1. fluent.exe 的管理员标记 ⭐⭐⭐
- HKCU 兼容性标记 `~ RUNASADMIN` → 非提权调用必报 **WinError 740**。用户不许改注册表。
- **绕法①（推荐）**：目录联接 `v242_plain` → `v242`，用 `v242_plain\fluent\ntbin\win64\fluent.exe`（本次 PyFluent 注入实测有效）。
- **绕法②**：同目录改名副本 `fluent_wb.exe`。
- **无效**：`__COMPAT_LAYER` 环境变量；把 exe 单独拷走（找不到安装根，秒退）。

### 2. 中文路径 ⭐⭐⭐
- Fluent 对含中文的目录路径打开失败/异常——**算例目录一律全英文**。
- 本机踩过：Agent 建的中文名目录用户"打不开"，全部改英文。

### 3. UDF 编译与加载
- **免显式编译**：删掉 `libudf` 目录（=Clean）后读算例，Fluent 自动用 MSVC 编译**cas 同目录**所有 .c 并加载。
- cas 里引用的 libudf 路径随 cas 保存：**换目录部署时要保证 libudf 在 cas 同目录**（或重新编译）。libudf 是否加载成功看读 cas 日志的函数清单（本机 15 个函数逐一列出）。
- 换电脑重编译：把 .c 放 cas 同目录 + 删 libudf → 读 cas 自动编。

### 4. 文件管理
- `cas.h5 + dat.h5` 成对读写；每 500 步 ckpt 快照极占空间（每组 50M+）——**结论提取后只留 final**。
- 读 cas 报错先看 transcript（.trn）尾部，别猜。

### 5. 资源纪律
- 启动任何新 Fluent 前 `tasklist | grep fluent`——**绝不抢正在跑的实验**（本项目靠 supervisor 等待释放实现无人值守）。
- 长跑必配 autosave（本次 `/file/auto-save data-frequency 1000` + root-name），中断不丢进度。

### 6. 实验判据口径
- 「熄火」计数必须**排除初始爬升段**（冷启动 P 从 0 上来，天然 <50% 目标），否则全是假阳性。
- 对照实验必须单变量 + 统一判据函数；续跑组与冷启动组的结论**不能混着看**（热态续跑 CV 0.06% 是送分题，冷启动才是真考题）。

---

## 三、PyFluent 坑（0.42 / Fluent 2024 R2）

### 1. 启动连接（本次最大坑）⭐⭐⭐
- `launch_fluent()` 在主机名解析为**局域网 IP** 的机器上连接被拒（`ALLOW_REMOTE_HOST_NOT_PROVIDED`），且 `launch_fluent` **不接受** `allow_remote_host` 参数（那是 `connect_to_fluent` 的）。
- **解法（两步法，已验证）**：
  ```python
  proc = subprocess.Popen([r"...\v242_plain\...\fluent.exe", "2ddp", "-g", "-driver", "null",
                           "-sifile=<tmp>/serverinfo.txt", "-nm",
                           "-command=(set-session-idle-timeout 3)"], cwd=workdir, env=env)
  # env.setdefault("AWP_ROOT242", r"D:\Program Files\ANSYS Inc242\v242")
  # 轮询等待 sifile 出现（约 10-20 秒）
  solver = pyfluent.connect_to_fluent(server_info_file_name=sifile,
                                      allow_remote_host=True,   # 必须
                                      insecure_mode=True,        # 免 TLS 证书，必须
                                      cleanup_on_exit=True)
  ```

### 2. stdout 重定向
- **不能用自定义对象替换 `sys.stdout`**（gRPC 拿不到真实 fd，卡死在 launch）。
- 用 fd 级：`os.dup2(文件.fileno(), 1/2)`。

### 3. settings API 结构（0.42 实测地图）
```
solver.settings
├── file                     # 'file' 顶层访问已 deprecated
├── setup.cell_zone_conditions
├── solution                 # 位置易找错！
│   ├── report_definitions   # ← report definitions 在 solution 下
│   │   └── volume/flux/expression/...   # 命名容器
│   ├── monitor
│   │   ├── residual
│   │   ├── report_files     # ← report file（输出文件）在 monitor 下，不在 report_definitions 下！
│   │   └── report_plots
│   ├── calculation_activity # 无 autosave！
│   └── run_calculation
└── ...
```
- `child_names` 是**属性**（list）不是方法。
- 命名容器**赋值创建**：`mon.report_files["name"] = {"file_name":..., "report_defs":[...], "frequency":10}`。
- 读已有 def 用 `obj.get_state()`；列全部对象名用 `get_object_names()`。

### 4. TUI 命令随版本变
- autosave 的 settings API 缺失 → 用 TUI：`/file/auto-save data-frequency 1000` + `/file/auto-save root-name ...`（**不是** `auto-save-data-frequency`，2024R2 报 invalid command）。
- TUI 命令一次给全参数，否则非交互模式卡提示。
- scheme_eval 已 deprecated（用 session.scheme），但仍能用。

---

## 四、案例：监控定义注入 cas（完整流程已验证）

1. cas 里若已预置 report definitions（本项目 10 个 volume defs），**先用 get_state() 盘点**，别重建；
2. 赋值创建 report file（每 10 迭代输出全部 defs）；
3. TUI 设 autosave；
4. `write_case + write_data` 写回；
5. **重新读 cas 验证持久化**（`verify_final.py`）——写入成功 ≠ 保存成功 ≠ 重开还在。

## 五、诊断方法论（比任何单条坑都重要）

1. **结果完全相同 → 配置没生效**（DT_SOFT 三组一模一样 ⇒ 降额不参与熄火）；
2. 逐迭代日志反推崩溃链条（I_A 两步砍 69% → 反推过冲 96kW → 定位限幅不对称）；
3. 一次"确诊"不算数——本项目温控阈值/电流限幅/β 增益换了三次靶才收敛到真因；
4. 改 config 前必读 UDF 的钳制与覆盖逻辑，改完用一个最小实验验证生效。
