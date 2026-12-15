#include "udf.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

/* ============================================================
   External conductivity function
   ============================================================ */
extern real air_electrical_conductivity_0_1atm(real temp);

/* ============================================================
   电流闭环控制 —— 公共定义（E2/E3/E4/E5 共用）
   物理模型、UDS 方程、洛伦兹力、电导率表、频率一律不改
   ============================================================ */
#define TARGET_POWER_W      30000.0
#define PLASMA_ZONE_ID      12
/* v1.2：诊断用 zone id（来自 define/boundary-conditions/list-zones）
   11 = zone_air（solid，3664 单元）  10 = zone_coil（solid，97 单元）
   14 = outlet（pressure-outlet，63 面） */
#define SOLID_AIR_ZONE_ID   11
#define SOLID_COIL_ZONE_ID  10
#define OUTLET_ZONE_ID      14
#define INITIAL_CURRENT_A   350.0
/* 2026-12-10：配置文件已固化到本文件静态变量，I_MAX/I_MIN 宏同步为 config 值 */
#define I_MIN_A             1.0
#define I_MAX_A             30000.0
#define LOG_FILE            "control_log.csv"
#define CONFIG_FILE         "control_config.txt"
/* ============================================================
   v1.1-C 关键说明（2026-12-12，按导师意见与 D3-2015 Fig.4 回改）
   ------------------------------------------------------------
   A. sigma 模型改为“两段式”，由 sigma_mode 选择：
        sigma_mode = 0（默认，v1.0/导师方案）：
            T <  sigma_switch(4550 K)  -> sigma = 1.0 S/m   （点火地板）
            T >= sigma_switch          -> sigma = 查表
          地板的作用：冷气有微弱导电性，RF 场能耦合进来把气体点亮。
          这是导师支持、工程上常用的做法，本身不是错误；它的风险是
          如果一直没有单元越过 4550 K，会形成“冷雾”稳定解，
          所以必须配合点火种子/足够的初始扰动一起用。
        sigma_mode = 1（配合种子）：
            全段查表，SIGMA_TABLE_MIN 仅防 0。此时冷态几乎不吸收功率，
            必须靠 4500 K 电离种子才能起弧。
     无论哪种模式，sigma 低于表下限都会被钳到 2.23349196e-8。

   B. 控制律回到文献 Fig.4 原样（ctrl_mode=1，默认）：
        ΔI = beta (P/Pc - 1) I，beta 只取 {0.0001, 1.0, 0.0} 三值。
      取消了 beta_mode=1 的“一步精确逆解”（P∝I² 反解），
      因为那会让任何稳态都显示 30000 W、并且电流动作过激。
      旧行为保留在 ctrl_mode=0 作对照。

   C. 功率口径：
        P_plasma(UDM7) —— 控制器反馈量（目标 30 kW 只用于调电流）；
        P_dep(UDM20)   —— 真正进入能量方程、沉积进气体的功率，
                          对外报告以它为准。定常时两者相等。
        q 只在 plasma 区计算，air/coil 置 0，避免“全域积分”被幽灵
        功率污染（v1.0 曾出现 592 kW 的假全域值）。
   ============================================================ */
#define SIGMA_TABLE_MIN     2.23349196e-8  /* = 表在 300 K 的值 [S/m] */
#define SIGMA_SWITCH_T      4550.0         /* 两段式阈值（sigma_mode=0 时生效） */
#define SIGMA_FLOOR         1.0            /* 点火地板 [S/m]，= 表在 4550 K 的值 */
#define SIGMA_LOW_TEMP      SIGMA_FLOOR
#define TWO_PI             6.283185307179586  /* 2*pi：轴对称体积换算，勿用局部 PI */
/* ------------------------------------------------------------
   UDM 命名表（v1.0 新增）
   数值与 v0.20 完全一致，只是把裸数字换成具名，防止串号。
   若与旧算例共用 .dat，编号必须保持不变。
   ------------------------------------------------------------ */
enum ICP_UDM
{
    ICP_UDM_SIGMA      = 0,   /* sigma_eff 有效电导率 [S/m]          */
    ICP_UDM_DA_DR      = 1,   /* dA_real/dr                          */
    ICP_UDM_DA_DZ      = 2,   /* dA_real/dz                          */
    ICP_UDM_DB_DR      = 3,   /* dA_imag/dr                          */
    ICP_UDM_DB_DZ      = 4,   /* dA_imag/dz                          */
    ICP_UDM_I_COIL     = 5,   /* 线圈电流 [A]，供云图/监视器          */
    ICP_UDM_A2         = 6,   /* |A|^2 = a^2 + b^2                   */
    ICP_UDM_Q_JOULE    = 7,   /* 精确焦耳热 0.5*w^2*sigma*|A|^2 [W/m3]*/
    ICP_UDM_FR         = 8,   /* 洛伦兹力 径向分量                    */
    ICP_UDM_FZ         = 9,   /* 洛伦兹力 轴向分量                    */
    ICP_UDM_A_OVER_R2  = 10,  /* a / r^2                             */
    ICP_UDM_B_OVER_R2  = 11,  /* b / r^2                             */
    ICP_UDM_E_RE       = 12,  /* 电场实部 w*b                         */
    ICP_UDM_E_IM       = 13,  /* 电场虚部 -w*a                        */
    ICP_UDM_J_RE       = 14,  /* 电流密度实部 sigma*E_re              */
    ICP_UDM_J_IM       = 15,  /* 电流密度虚部 sigma*E_im              */
    ICP_UDM_BZ_RE      = 16,  /* 磁感应强度 z 分量 实部 a/r + da/dz     */
    ICP_UDM_BZ_IM      = 17,  /* 磁感应强度 z 分量 虚部 b/r + db/dz     */
    ICP_UDM_BR_RE      = 18,  /* 磁感应强度 r 分量 实部 -da/dr          */
    ICP_UDM_BR_IM      = 19,  /* 磁感应强度 r 分量 虚部 -db/dr          */
    ICP_UDM_Q_USE      = 20   /* 限幅后进入能量方程的热源 [W/m3]       */
};

/* ------------------------------------------------------------
   headless(no_gui_or_graphics) 首迭代 UDS 梯度尚未分配，
   C_UDSI_G 返回 NULL，直接取值会 SIGSEGV（fluent-0-error.log
   栈：Flow_Iterate -> solver_update）。这里只做空指针保护，
   梯度可用时取原值，公式与历史成功算例逐字一致。
   ------------------------------------------------------------ */
static real safe_udsg(cell_t c, Thread *t, int uds, int dir)
{
#if !RP_HOST
    Svar sv;
    real *g;
    if (t == NULL) return 0.0;
    /* 第一次 ADJUST 时 UDS 梯度存储尚未分配：此时 C_UDSI_G 是野指针，
       必须先判断 SV 是否已分配，否则 Fluent 首迭代 SIGSEGV。 */
    sv = SV_UDSI_G(uds);
    if (!SV_ALLOCATED_P(t, sv)) return 0.0;
    g = (real *)C_STORAGE_R_NV(c, t, sv);
    return (g != NULL) ? g[dir] : 0.0;
#else
    return 0.0;
#endif
}

static real coil_current       = INITIAL_CURRENT_A;
static real plasma_power       = 0.0;
/* v1.1-C：实际沉积功率 = plasma 区 Σ(UDM20 * V) * 2π。
   UDM20 是能量方程真正拿到的热源（含 q_growth 限幅），因此它才是
   "真正进入气体的功率"。plasma_power(UDM7) 仍作控制器反馈量，
   两者在定常时相等；不等就说明限幅还在起作用、解没定常。 */
static real plasma_power_dep   = 0.0;
static real tmax_plasma        = 300.0;
static real tmax_global        = 300.0;
static real tmax_prev          = 300.0;
static real p_prev             = 0.0;
static real rise               = 0.0;
static real beta               = 0.0;
static real dt_peak            = 0.0;
/* ==== 保护逻辑实验开关（2026-12-10 配置已固化，值与 control_config.txt 一致） ==== */
static int   derate_mode      = 2;      /* DERATE_MODE=2：线性降额 + 功率地板 */
static real  dt_filter_alpha  = 0.033;  /* 任务书 4.4：约 30 迭代步时间常数（config 未列，保留） */
static real  dt_filtered      = 0.0;
static int   derate_state     = 0;      /* 滞环状态（任务书 4.5） */
static real  power_floor_frac = 0.85;   /* POWER_FLOOR_FRAC=0.85 */
static real  hyst_exit_frac   = 0.8;    /* 任务书 4.5：低于 0.8*DT_SOFT 退出（config 未列，保留） */
static int   derate_active    = 0;      /* 本步保护是否生效（日志用） */
static real  derate_ratio     = 1.0;    /* 本步降额系数（日志用） */
static real uds0_max_plasma    = 0.0;
static real uds1_max_plasma    = 0.0;
static real I_old              = INITIAL_CURRENT_A;
static real dI                 = 0.0;
static real dI_pct             = 0.0;
static int  iter_index         = 0;
static int  ctrl_counter       = 0;
static int  ctrl_action        = 0;
static int  state_loaded       = 0;
static int  iter_offset        = 8000; /* ITER_OFFSET=8000（沿用 E19 断点续跑编号） */
static int  sigma_guard       = 0;      /* SIGMA_GUARD=0：sigma 前馈限流关闭 */
static real i_sigma_ref       = 19000.0; /* SIGMA_REF_I=19000 A */
static real sigma_t_margin    = 100.0;  /* SIGMA_T_MARGIN=100 K */
static real sigma_hot         = 1.0;
static real i_ceiling         = 0.0;
static real t_derate_soft     = 14000.0; /* T_DERATE_SOFT=14000 K */
static real t_derate_band     = 6000.0;  /* T_DERATE_BAND=6000 K */
/* E11：线性场缩放（UDS 方程对线圈电流线性） */
static int  field_follow      = 1;      /* FIELD_FOLLOW=1 */
static real scale_min         = 0.01;   /* SCALE_MIN=0.01 */
static real scale_max         = 20.0;   /* SCALE_MAX=20.0 */
static real field_scale_last  = 1.0;
static int  beta_mode         = 1;      /* BETA_MODE=1：稳态二次对象自适应 beta */
static real sigma_eff         = 1.0;    /* |A|^2 加权有效电导率 */
static real p_set_w           = 30000.0;/* 温度保护后的实际功率设定 */
static real dt_soft           = 120.0;  /* DT_SOFT=120 K */
static real q_growth          = 1.12;   /* Q_GROWTH=1.12 能量源单迭代最大增幅 */
static int  q_limit_on        = 1;      /* Q_LIMIT=1 局部热源限幅开关 */

/* ============================================================
   2026-12-10：control_config.txt 全部参数已固化到源码
   （原 EXTERN 配置文件读取已停用，改代码即可调参）
   ============================================================ */
static real Kp            = 0.02;    /* 未列入 config，保留编译默认 */
static real max_rate      = 0.05;    /* MAX_RATE=0.05 */
static real p_floor       = 0.001;   /* P_FLOOR=0.001 W */
static real t_soft        = 12000.0; /* T_SOFT=12000 K */
static real t_hard        = 16000.0; /* T_HARD=16000 K */
static real dt_limit      = 600.0;   /* DT_LIMIT=600 K */
static int  ctrl_interval = 1;       /* CONTROL_INTERVAL=1 */
static int  temp_guard    = 1;       /* TEMP_GUARD=1：温度保护启用 */
/* 点火后 sigma 跃升会使功率暴涨，降流能力必须快于升流 */
static real i_max_a       = 30000.0; /* I_MAX_A=30000 A */
static real i_min_a       = 1.0;     /* I_MIN_A=1.0 A */
static real max_down_rate = 0.95;    /* MAX_DOWN_RATE=0.95 */

/* D3（桌面 D3-2015-PST 论文，§2.4 + Fig.4）控制参数
   v1.1-C：默认值改为文献原值 beta_low=1e-4 / beta_high=1.0 */
static real beta_low      = 0.0001;  /* Fig.4 低压分支 */
static real beta_high     = 1.0;     /* Fig.4 高压分支 */
static real beta_cold     = 0.0001;  /* BETA_COLD=0.0001 */
static real ramp_cold     = 0.02;    /* RAMP_COLD=0.02 */
static real p_ignite      = 10.0;    /* P_IGNITE=10 W */
/* v1.1/E1：冷态电流上限。
   去掉 sigma 地板后，冷态吸收功率从"几万瓦"掉到"不到 1 W"，
   若仍沿用 ramp_cold 无限制爬升，控制器会一路把电流推到 I_MAX=30000 A
   去追一个永远追不到的 30 kW（真实空气在 300 K 不导电）。
   这个上限保证"没点火就停在合理电流上等种子"，而不是把算例烧穿。 */
static real i_cold_max     = 800.0;

/* ============================================================
   v1.1-C（2026-12-12）：控制律切回文献原样 + sigma 两段式开关
   ------------------------------------------------------------
   依据 D3-2015-PST (Yu Minghao et al.) §2.4 原文与 Fig.4 流程图：
       I^{n+1} = I^n + ΔI^n ,  ΔI^n = β (P / P_c^n − 1) I^n
       β 三分支（Fig.4 原样）：
         P_c < P  且 P_c < P_c^{n-1}   → β = 0.0001   （低于目标且在降：微步）
         P_c ≥ P  且 P_c ≥ P_c^{n-1}   → β = 1.0      （已达目标且在升：重挫）
         其余                          → β = 0.0      （趋势在改善：本步不动）
   本文档 figure 4 就是这套，β 只有这三个离散值。

   ctrl_mode = 0 : 旧行为（beta_mode=1 的一步精确逆解 / 工程增补分支）
   ctrl_mode = 1 : 文献 Fig.4 原样（默认）
   beta_zero_mode = 0 : β=0 分支严格"本步不动"（文献原样）
   beta_zero_mode = 1 : β=0 分支按 beta_low 处理（稳态迭代下的工程适配，
                        否则 P_c 单调上升期间电流会永久冻结）
   ============================================================ */
static int  ctrl_mode      = 1;
static int  beta_zero_mode = 1;

/* sigma_mode = 0 : 两段式（T < switch 取 1.0 S/m 点火地板，之后查表）
   sigma_mode = 1 : 纯查表（需配合电离种子） */
static int  sigma_mode     = 0;
static real sigma_switch_t = 4550.0;

/* ------------------------------------------------------------
   icp_load_params() —— 运行时参数覆盖（可选）

   在 case 所在目录放一个 icp_params.txt，按 "key value" 每行一项，
   即可在不重编译的前提下切换控制律/sigma 模型。文件不存在则全部
   沿用源码默认值。只允许覆盖下列"模式开关"，物理常量（如
   SIGMA_TABLE_MIN）故意不开放，防止被改坏。

   支持的 key：
     ctrl_mode        0=旧行为(一步逆解)  1=文献 Fig.4 原样
     beta_zero_mode   0=β=0 严格不动      1=β=0 按 beta_low 处理
     beta_low         β 低压分支（文献 0.0001）
     beta_high        β 高压分支（文献 1.0）
     beta_cold        P<P_ignite 时的 β
     sigma_mode       0=两段式(1 S/m 地板)  1=纯查表
     sigma_switch     两段式切换温度 [K]
     seed_temp        点火种子温度 [K]
     i_cold_max       冷态电流上限 [A]
     field_follow     1=启用 A 场按电流比例缩放（默认 1）
   ------------------------------------------------------------ */
/* 种子参数（提前声明，供 icp_load_params() 覆盖；语义见 §点火种子） */
static real seed_temp    = 4500.0;   /* 种子温度 [K]：真实表在此 sigma≈0.81 S/m */
static real seed_radius  = 1.0e9;    /* 只种 r <= seed_radius 的单元（默认整区） */
static int  seed_pending = 1;        /* 只尝试一次 */

/* ------------------------------------------------------------
   v1.2（2026-12-12）：能量闭合诊断量 + 功率死区
   ------------------------------------------------------------
   上一版发现"电流一直升、温度一直降、P/I^2 从 21 掉到 12"。
   三种控制器都同向漂移，说明不是控制器问题，而是被控对象本身
   没有稳态：外壁 wall_farfield 是 Heat Flux=0（绝热），30 kW 里
   只有一小部分被气流带出 outlet，剩下的热量在计算域里无处可去，
   稳态方程根本没有解，温度场只能每步缓慢膨胀 → 电离区外扩 →
   |A| 与 σ 的重叠变差 → 同样电流下沉积功率变小。

   为了把这条链子量化，每步记录：
     Tair_max/Tair_avg  固体空气区(11)温度 —— 外壁温度的代表值
     Tcoil_max          线圈区(10)温度
     Tout_mw/ mdot_out  outlet 质量加权温度与流量 —— 气流带走的焓
     P_over_I2          P/I^2 [W/A^2] —— 耦合强度，漂移的直接指标
   ------------------------------------------------------------ */
static real tair_max   = 300.0;
static real tair_avg   = 300.0;
static real tcoil_max  = 300.0;
static real tout_mw    = 300.0;
static real mdot_out   = 0.0;
static real mdot_net   = 0.0;
static real p_over_i2  = 0.0;

/* 功率死区：|P-Pt|/Pt 小于该比例时不动作（防止在设定值附近来回试探） */
static real p_deadband = 0.01;


static void icp_load_params(void)
{
    FILE *fp;
    char line[256], key[64];
    real v;

    fp = fopen("icp_params.txt", "r");
    if (fp == NULL)
        return;

    while (fgets(line, sizeof(line), fp) != NULL)
    {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r')
            continue;
        if (sscanf(line, "%63s %lf", key, &v) != 2)
            continue;

        if      (strcmp(key, "ctrl_mode") == 0)      ctrl_mode = (int)v;
        else if (strcmp(key, "beta_zero_mode") == 0) beta_zero_mode = (int)v;
        else if (strcmp(key, "beta_low") == 0)       beta_low = v;
        else if (strcmp(key, "beta_high") == 0)      beta_high = v;
        else if (strcmp(key, "beta_cold") == 0)      beta_cold = v;
        else if (strcmp(key, "sigma_mode") == 0)     sigma_mode = (int)v;
        else if (strcmp(key, "sigma_switch") == 0)   sigma_switch_t = v;
        else if (strcmp(key, "seed_temp") == 0)      seed_temp = v;
        else if (strcmp(key, "i_cold_max") == 0)     i_cold_max = v;
        else if (strcmp(key, "field_follow") == 0)   field_follow = (int)v;
        /* v1.2 */
        else if (strcmp(key, "p_deadband") == 0)     p_deadband = v;
        else if (strcmp(key, "max_rate") == 0)       max_rate = v;
        else if (strcmp(key, "max_down_rate") == 0)  max_down_rate = v;
        else if (strcmp(key, "ramp_cold") == 0)      ramp_cold = v;
        else if (strcmp(key, "q_growth") == 0)       q_growth = v;
    }
    fclose(fp);

    Message("[ICP_PARAMS] ctrl_mode=%d beta_zero_mode=%d beta_low=%.4g "
            "beta_high=%.4g sigma_mode=%d sigma_switch=%.0f seed_temp=%.0f "
            "i_cold_max=%.0f field_follow=%d p_deadband=%.3f "
            "max_rate=%.3f max_down_rate=%.2f ramp_cold=%.3f q_growth=%.3f\n",
            ctrl_mode, beta_zero_mode, beta_low, beta_high,
            sigma_mode, sigma_switch_t, seed_temp, i_cold_max,
            field_follow, p_deadband, max_rate, max_down_rate,
            ramp_cold, q_growth);
}

/* ------------------------------------------------------------
   2026-12-10：参数已全部固化到本文件静态变量默认值。
   本函数保留为空操作（no-op），确保遗留 control_config.txt 不再覆盖源码值。
   调参方式：直接改上方静态变量的初始化值，重新编译 libudf。
   ------------------------------------------------------------ */
static void load_control_config(void)
{
#if !RP_HOST
    return;  /* 已固化配置，忽略外部文件 */
#if 0
    FILE *fp = fopen(CONFIG_FILE, "r");
    char line[256], key[64];
    real v;

    if (fp == NULL)
        return;

    while (fgets(line, sizeof(line), fp) != NULL)
    {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r')
            continue;
        if (sscanf(line, "%63s %lf", key, &v) != 2)
            continue;

        if      (strcmp(key, "KP") == 0)               Kp = v;
        else if (strcmp(key, "MAX_RATE") == 0)         max_rate = v;
        else if (strcmp(key, "P_FLOOR") == 0)          p_floor = v;
        else if (strcmp(key, "T_SOFT") == 0)           t_soft = v;
        else if (strcmp(key, "T_HARD") == 0)           t_hard = v;
        else if (strcmp(key, "DT_LIMIT") == 0)         dt_limit = v;
        else if (strcmp(key, "CONTROL_INTERVAL") == 0) ctrl_interval = (int)v;
        else if (strcmp(key, "TEMP_GUARD") == 0)       temp_guard = (int)v;
        else if (strcmp(key, "BETA_LOW") == 0)         beta_low = v;
        else if (strcmp(key, "BETA_HIGH") == 0)        beta_high = v;
        else if (strcmp(key, "BETA_COLD") == 0)        beta_cold = v;
        else if (strcmp(key, "RAMP_COLD") == 0)        ramp_cold = v;
        else if (strcmp(key, "P_IGNITE") == 0)         p_ignite = v;
        else if (strcmp(key, "I_MAX_A") == 0)          i_max_a = v;
        else if (strcmp(key, "I_MIN_A") == 0)          i_min_a = v;
        else if (strcmp(key, "MAX_DOWN_RATE") == 0)    max_down_rate = v;
        else if (strcmp(key, "ITER_OFFSET") == 0)      iter_offset = (int)v;
        else if (strcmp(key, "SIGMA_GUARD") == 0)      sigma_guard = (int)v;
        else if (strcmp(key, "SIGMA_REF_I") == 0)      i_sigma_ref = v;
        else if (strcmp(key, "SIGMA_T_MARGIN") == 0)   sigma_t_margin = v;
        else if (strcmp(key, "T_DERATE_SOFT") == 0)     t_derate_soft = v;
        else if (strcmp(key, "T_DERATE_BAND") == 0)     t_derate_band = v;
        else if (strcmp(key, "FIELD_FOLLOW") == 0)     field_follow = (int)v;
        else if (strcmp(key, "BETA_MODE") == 0)        beta_mode = (int)v;
        else if (strcmp(key, "DT_SOFT") == 0)          dt_soft = v;
        else if (strcmp(key, "Q_GROWTH") == 0)         q_growth = v;
        else if (strcmp(key, "Q_LIMIT") == 0)          q_limit_on = (int)v;
        else if (strcmp(key, "DERATE_MODE") == 0)      derate_mode = (int)v;
        else if (strcmp(key, "DT_FILTER_ALPHA") == 0)  dt_filter_alpha = v;
        else if (strcmp(key, "POWER_FLOOR_FRAC") == 0) power_floor_frac = v;
        else if (strcmp(key, "HYST_EXIT_FRAC") == 0)   hyst_exit_frac = v;
        else if (strcmp(key, "RESET_FILTER") == 0)     { if ((int)v) { dt_filtered = 0.0; derate_state = 0; } }
        else if (strcmp(key, "SCALE_MIN") == 0)        scale_min = v;
        else if (strcmp(key, "SCALE_MAX") == 0)        scale_max = v;
    }
    fclose(fp);

    if (ctrl_interval < 1)   ctrl_interval = 1;
    if (max_rate < 0.0)      max_rate = 0.0;
    if (max_rate > 0.5)      max_rate = 0.5;
    if (ramp_cold < 0.0)     ramp_cold = 0.0;
    if (ramp_cold > max_rate) ramp_cold = max_rate;
    if (max_down_rate < max_rate) max_down_rate = max_rate;
    if (max_down_rate > 0.9)  max_down_rate = 0.9;
    if (i_max_a < i_min_a)    i_max_a = I_MAX_A;
    if (i_min_a < 1.0)        i_min_a = I_MIN_A;
    if (p_floor < 1.0e-6)    p_floor = 1.0e-6;
#endif /* 原文件读取逻辑，已禁用 */
#endif /* !RP_HOST */
}



/* ============================================================
   DEFINE_ADJUST
   ============================================================ */

/* ============================================================
   v1.1 / E2：点火种子（一次性初值干预）

   为什么需要：
     去掉 sigma 地板后，300 K 空气 sigma=2.23e-8 S/m，感应焦耳热只有
     亚瓦级。单温平衡模型没有击穿/电离动力学，模型自己永远点不着——
     这是单温模型的固有边界，不是数值 bug。

     工程做法：给一个初始高温种子（等效于实际装置的点火/预电离），
     让 sigma 进入真实表的高电导支，之后靠 sigma(T) 正反馈自持。
     注意这只改"初始场"一次，之后温度完全由能量方程决定；种子维持
     不住就会自己熄灭，这正好是判断结果可信与否的依据。

   触发方式：run 目录下存在 ignite.flag 文件时，第一迭代的 ADJUST
   入口执行一次。不用 DEFINE_ON_DEMAND 是因为并行下 on-demand 的
   Message 输出与执行进程不确定，容易造成"以为播了其实没播"。
   ============================================================ */

/* 种子参数提前到静态区，供 icp_load_params() 覆盖 */
/* 种子参数已在静态区提前声明（见 icp_load_params 之前） */

static void icp_apply_seed(Domain *d)
{
#if !RP_HOST
    Thread *t;
    cell_t c;
    int n_seed = 0;
    real v_seed = 0.0;
    real t_before = 0.0;

    thread_loop_c(t, d)
    {
        real xc[ND_ND];
        if (THREAD_ID(t) != PLASMA_ZONE_ID) continue;

        begin_c_loop(c, t)
        {
            if (C_T(c, t) > t_before) t_before = C_T(c, t);
            C_CENTROID(xc, c, t);
            if (xc[1] <= seed_radius)
            {
                C_T(c, t) = seed_temp;
                v_seed += C_VOLUME(c, t);
                n_seed++;
            }
        }
        end_c_loop(c, t)
    }

    n_seed = PRF_GRSUM1(n_seed);
    v_seed = PRF_GRSUM1(v_seed);
    t_before = PRF_GRHIGH1(t_before);

    Message("[ICP_SEED] 播种：%d 单元 -> %.0f K，体积 %.6e m3 (x2pi=%.6e)，"
            "播种前 Tmax=%.1f K\n",
            n_seed, seed_temp, v_seed, TWO_PI * v_seed, t_before);
#endif
}

/* ============================================================
   v1.2：场分布快照
   ------------------------------------------------------------
   每隔固定步数把等离子体区的 (x, r, T, q, |A|) 全量落盘。
   目的：判断"耦合变差"到底是
     (a) 通道径向扩张（q 峰值外移、宽度变大）
     (b) 通道轴向拉长（下游低 |A| 区被点亮）
     (c) 只是幅值变化（形状不变）
   这些都是事后从 control_log 看不出来的。
   ============================================================ */
static void icp_dump_profile(Domain *d, int it)
{
#if !RP_HOST
    char fn[128];
    FILE *fp;
    Thread *t;
    cell_t c;

    sprintf(fn, "profile_it%d.csv", it);
    fp = fopen(fn, "w");
    if (fp == NULL) return;

    fprintf(fp, "x,r,T,q,absA,sigma,vol\n");
    thread_loop_c(t, d)
    {
        if (THREAD_ID(t) != PLASMA_ZONE_ID) continue;
        begin_c_loop_int(c, t)
        {
            real xc[ND_ND];
            C_CENTROID(xc, c, t);
            fprintf(fp, "%.6e,%.6e,%.4f,%.6e,%.6e,%.6e,%.6e\n",
                    xc[0], xc[1], C_T(c, t),
                    C_UDMI(c, t, ICP_UDM_Q_JOULE),
                    sqrt(C_UDMI(c, t, ICP_UDM_A2)),
                    C_UDMI(c, t, ICP_UDM_SIGMA),
                    C_VOLUME(c, t));
        }
        end_c_loop_int(c, t)
    }
    fclose(fp);
    Message("[ICP_PROFILE] 已写 %s\n", fn);
#endif
}

DEFINE_ADJUST(my_adjust, d)
{
#if !RP_HOST
    /* ---------- v1.0 新增 A：启动自检（只做一次） ----------
       UDS/UDM 数量配错时 Fluent 不报错，只会读到越界或未分配的存储，
       然后一路算到几千步才"看起来不对"。这里第一次调用就中止。
       只查一次的理由：n_uds / n_udm 在 case 读入后就固定了，没必要每步查；
       而且不要把 Data_Valid_P() 之类每步都可能为假的条件放在函数入口做
       early return——一旦返回就会静默跳过整个功率闭环，极难排查。 */
    {
        static int icp_checked = 0;
        if (!icp_checked)
        {
            icp_checked = 1;
            if (n_uds < 2)
                Internal_Error("ICP v1.0: UDS count < 2, need A_real(A_theta) and A_imag\n");
            if (n_udm < 21)
                Internal_Error("ICP v1.0: UDM count < 21, check case settings\n");
            icp_load_params();
        }
    }

    /* v1.1/D-08：数据有效性守卫。
       首迭代 UDS 梯度未分配时，safe_udsg 已兜住梯度，但 σ、q、功率统计
       仍会用未初始化的场算一遍，污染 control_log.csv 第一行。
       参考 A/B 的每个 ADJUST 入口都有这个判断。
       注意：只在这里返回一次，绝不能放在函数最开头做成"每步都可能早退"，
       否则某步数据无效时整个功率闭环会被静默跳过（v1.0 注释已警告过）。 */
    if (!Data_Valid_P())
        return;

    /* v1.1/E2：一次性点火种子（文件触发，保证在 node 进程执行） */
    if (seed_pending)
    {
        FILE *fp_seed = fopen("ignite.flag", "r");
        seed_pending = 0;
        if (fp_seed != NULL)
        {
            fclose(fp_seed);
            icp_apply_seed(d);
        }
    }

    real I_field_beg;   /* 本次 ADJUST 开始时场对应的线圈电流 */
    /* 断点续跑：从 control_state.txt 恢复上次控制电流（DLL 静态变量会重置） */
    if (!state_loaded)
    {
        FILE *fp = fopen("control_state.txt", "r");
        state_loaded = 1;
        if (fp != NULL)
        {
            real v = 0.0, tv = 0.0, pv = 0.0;
            int n = fscanf(fp, "%lf %lf %lf", &v, &tv, &pv);
            if (n >= 1 && v > 0.0) coil_current = v;
            if (n >= 2 && tv > 0.0) { tmax_prev = tv; tmax_plasma = tv; }
            if (n >= 3) p_prev = pv;
            fclose(fp);
        }
    }
    I_field_beg = coil_current;
#endif
#if !RP_HOST
    /* 二级保险：P ∝ sigma(T)*I^2，T 越过 4550 K 后 sigma 陡升形成正反馈。
       用 I <= I_ref/sqrt(sigma(Tmax+margin)) 前馈限流，温度保护优先于功率追踪。
       tmax_plasma 为上一迭代监测值（滞后 1 步），margin 用于提前预判。 */
    if (sigma_guard && iter_index > 0)
    {
        real Te = tmax_plasma + sigma_t_margin;
        if (Te > 30000.0) Te = 30000.0;
        sigma_hot = (Te < SIGMA_SWITCH_T)
                    ? SIGMA_LOW_TEMP
                    : air_electrical_conductivity_0_1atm(Te);
        if (sigma_hot < SIGMA_LOW_TEMP) sigma_hot = SIGMA_LOW_TEMP;

        /* E11 冷态自适应标定：sigma=1 时 P = k*I^2，由当前 (I,P) 反推
           达到 30 kW 所需的冷态电流 iref。点火 (sigma_hot>1) 后冻结，
           于是 I <= iref/sqrt(sigma) 自动把 P 维持在 30 kW。
           避免 E9/E10 手工猜 SIGMA_REF_I 导致的过/欠限流。 */
        if (sigma_hot <= SIGMA_LOW_TEMP && plasma_power > 1.0 && iter_index > 1)
        {
            real iref = coil_current * sqrt(TARGET_POWER_W / plasma_power);
            if (iref > i_min_a && iref < i_max_a) i_sigma_ref = iref;
        }
        /* 温度保护优先级高于功率追踪：T 接近软上限时按 tfac 线性降额，
           使 P ∝ tfac^2 随温度下降，形成负反馈，抑制 sigma 正反馈爆燃。 */
        {
            real tfac = 1.0;
            if (t_derate_band > 1.0)
            {
                tfac = (t_derate_soft + t_derate_band - tmax_plasma) / t_derate_band;
                if (tfac > 1.0)  tfac = 1.0;
                if (tfac < 0.02) tfac = 0.02;
            }
            i_ceiling = (i_sigma_ref / sqrt(sigma_hot)) * tfac;
        }
        if (coil_current > i_ceiling && plasma_power >= TARGET_POWER_W)
            coil_current = i_ceiling;
        if (coil_current < i_min_a)   coil_current = i_min_a;
    }
#endif
    real OMIGA = 10.68e6;

    Thread* t;
    cell_t c;

    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            real xc[ND_ND];
            real temp;
            real x;
            real r;

            C_CENTROID(xc, c, t);

            temp = C_T(c, t);

            x = xc[0];
            r = xc[1];

            if (r < 1e-10)
                r = 1e-10;


            /* =================================================
               Electrical conductivity  (v1.1 / E1 修正)

               旧代码：T < 4550 K 取常数 1 S/m，T >= 4550 K 查表。
               这把冷态空气当良导体，是虚假焦耳热的唯一来源。

               新代码：全温度段取表值。表在 300 K 给 2.2335e-8 S/m，
               在 4550 K 给约 1 S/m——两者差 4.5e7 倍，正是旧地板
               凭空多出来的那部分功率。
               ================================================= */

            {
                real sig;
                if (sigma_mode == 0)
                {
                    /* 两段式（v1.0 / 老师方案）：低温取点火地板 1 S/m，
                       温度过阈值后切查表。地板的作用是让冷气在初始阶段
                       有微弱导电性，RF 场能耦合进来、把气体点亮；一旦
                       局部温度越过 SIGMA_SWITCH_T，就交给真实物性。 */
                    if (temp < sigma_switch_t)
                        sig = SIGMA_FLOOR;
                    else
                        sig = air_electrical_conductivity_0_1atm(temp);
                }
                else
                {
                    /* 纯查表：配合 4500 K 电离种子使用，不含任何地板。 */
                    sig = air_electrical_conductivity_0_1atm(temp);
                }
                if (sig < SIGMA_TABLE_MIN)
                    sig = SIGMA_TABLE_MIN;
                C_UDMI(c, t, ICP_UDM_SIGMA) = sig;
            }


            /* =================================================
               UDS gradients
               ================================================= */

            C_UDMI(c, t, ICP_UDM_DA_DR) = safe_udsg(c, t, 0, 0); /* ax */
            C_UDMI(c, t, ICP_UDM_DA_DZ) = safe_udsg(c, t, 0, 1); /* ay */

            C_UDMI(c, t, ICP_UDM_DB_DR) = safe_udsg(c, t, 1, 0); /* bx */
            C_UDMI(c, t, ICP_UDM_DB_DZ) = safe_udsg(c, t, 1, 1); /* by */


            /* =================================================
               A real/imaginary magnitude
               ================================================= */

            C_UDMI(c, t, ICP_UDM_A2) =
                C_UDSI(c, t, 0) * C_UDSI(c, t, 0)
                + C_UDSI(c, t, 1) * C_UDSI(c, t, 1);


            /* =================================================
               Joule heating density

               q = 0.5 * omega^2 * sigma * (A^2 + B^2)
               ================================================= */

            /* UDM7 = 精确 q_J，用于功率积分与 D3 控制律（不平滑）。
               UDM20 = 能量方程实际使用的热源，限制单迭代局部增幅，
               抑制 sigma(T) 正反馈导致的单步温度爆跳。稳态两者相等。

               v1.1-C：只在 plasma 区(zone 12)计算。理由：
                 1) 能量源 energy_Joule 也只挂在 plasma 区，别的区算了也不用；
                 2) v1.0 曾因此在 air/coil 的 sigma 地板上"算"出 562 kW
                    幽灵功率，导致"全域积分"是 plasma 区的 19.8 倍（D-15）。
                    置 0 之后，全域积分与等离子体积分恒等，任何后处理
                    都不可能再被这个口径坑到。 */
            if (THREAD_ID(t) == PLASMA_ZONE_ID)
            {
                real q_raw = 0.5 * OMIGA * OMIGA
                           * C_UDMI(c, t, ICP_UDM_SIGMA) * C_UDMI(c, t, ICP_UDM_A2);
                real q_old = C_UDMI(c, t, ICP_UDM_Q_USE);
                real q_use = q_raw;

                C_UDMI(c, t, ICP_UDM_Q_JOULE) = q_raw;
                if (q_limit_on && q_old > 0.0 && q_raw > q_old * q_growth)
                    q_use = q_old * q_growth;
                C_UDMI(c, t, ICP_UDM_Q_USE) = q_use;
            }
            else
            {
                C_UDMI(c, t, ICP_UDM_Q_JOULE) = 0.0;
                C_UDMI(c, t, ICP_UDM_Q_USE)   = 0.0;
            }


            /* =================================================
               Lorentz force
               ================================================= */

            C_UDMI(c, t, ICP_UDM_FR) =
                -0.5
                * OMIGA
                * C_UDMI(c, t, ICP_UDM_SIGMA)
                *
                (
                    C_UDSI(c, t, 0)
                    * safe_udsg(c, t, 1, 1)
                    -
                    C_UDSI(c, t, 1)
                    * safe_udsg(c, t, 0, 1)
                    );


            C_UDMI(c, t, ICP_UDM_FZ) =
                -0.5
                * OMIGA
                * C_UDMI(c, t, ICP_UDM_SIGMA)
                *
                (
                    C_UDSI(c, t, 0)
                    * safe_udsg(c, t, 1, 0)
                    -
                    C_UDSI(c, t, 1)
                    * safe_udsg(c, t, 0, 0)
                    );


            /* =================================================
               a/r^2 and b/r^2
               ================================================= */

            C_UDMI(c, t, ICP_UDM_A_OVER_R2) =
                C_UDSI(c, t, 0) / (r * r);

            C_UDMI(c, t, ICP_UDM_B_OVER_R2) =
                C_UDSI(c, t, 1) / (r * r);


            /* =================================================
               Electric field
               ================================================= */

            C_UDMI(c, t, ICP_UDM_E_RE) =
                OMIGA * C_UDSI(c, t, 1);

            C_UDMI(c, t, ICP_UDM_E_IM) =
                -OMIGA * C_UDSI(c, t, 0);


            /* =================================================
               Current density
               ================================================= */

            C_UDMI(c, t, ICP_UDM_J_RE) =
                C_UDMI(c, t, ICP_UDM_SIGMA)
                * C_UDMI(c, t, ICP_UDM_E_RE);

            C_UDMI(c, t, ICP_UDM_J_IM) =
                C_UDMI(c, t, ICP_UDM_SIGMA)
                * C_UDMI(c, t, ICP_UDM_E_IM);


            /* =================================================
               Bz
               ================================================= */

            C_UDMI(c, t, ICP_UDM_BZ_RE) =
                C_UDSI(c, t, 0) / r
                + safe_udsg(c, t, 0, 1);

            C_UDMI(c, t, ICP_UDM_BZ_IM) =
                C_UDSI(c, t, 1) / r
                + safe_udsg(c, t, 1, 1);


            /* =================================================
               Br
               ================================================= */

            C_UDMI(c, t, ICP_UDM_BR_RE) =
                -safe_udsg(c, t, 0, 0);

            C_UDMI(c, t, ICP_UDM_BR_IM) =
                -safe_udsg(c, t, 1, 0);

        }

        end_c_loop(c, t)
    }

    /* 2026-12-10：原"追加段 A"的 UDM5 写入已移至本函数末尾。
       原因：原位置在控制器更新 coil_current 之前，导致云图/监视器里的
       UDM5 比 control_log.csv 记录的电流滞后一步（爬升段尤其明显）。
       现在 UDM5 在控制器更新之后写入，与日志和求解实际使用的电流一致。 */

    /* ================================================================
       追加段 B：只统计 plasma 区(zone 12)的焦耳热积分与温度/UDS 极值
       注意：C_VOLUME 在 2D 轴对称下已含 2*pi*r，不能再乘
       ================================================================ */
    {
        Thread *tm;
        cell_t cm;

        real p_local = 0.0;
        real p_dep_local = 0.0;   /* v1.1-C：实际进入能量方程的积分(UDM20) */
        real sw_local = 0.0;   /* sum(sigma*|A|^2*V) */
        real aw_local = 0.0;   /* sum(|A|^2*V)       */
        real tp_local = 0.0;
        real tg_local = 0.0;
        real u0_local = 0.0;
        real u1_local = 0.0;

        thread_loop_c(tm, d)
        {
            real tg = 0.0;

            /* v1.0 修正：统计量必须只遍历内部单元。
               begin_c_loop 在并行下含 ghost 单元，配合 PRF_GRSUM1 会把
               分区边界重复计入，导致 P_plasma 偏高、控制器误判。 */
            begin_c_loop_int(cm, tm)
            {
                if (C_T(cm, tm) > tg)
                    tg = C_T(cm, tm);
            }
            end_c_loop(cm, tm)

            if (tg > tg_local)
                tg_local = tg;

            if (THREAD_ID(tm) == PLASMA_ZONE_ID)
            {
                begin_c_loop_int(cm, tm)
                {
                    real a0 = C_UDSI(cm, tm, 0);
                    real a1 = C_UDSI(cm, tm, 1);

                    if (a0 < 0.0) a0 = -a0;
                    if (a1 < 0.0) a1 = -a1;

                    if (a0 > u0_local) u0_local = a0;
                    if (a1 > u1_local) u1_local = a1;

                    if (C_T(cm, tm) > tp_local)
                        tp_local = C_T(cm, tm);

                    /* UDM7 = q_J = 0.5*sigma*omega^2*|A|^2 [W/m^3] */
                    {
                        real cv = C_VOLUME(cm, tm);
                        real a2 = C_UDMI(cm, tm, ICP_UDM_A2);
                        p_local  += C_UDMI(cm, tm, ICP_UDM_Q_JOULE) * cv;
                        p_dep_local += C_UDMI(cm, tm, ICP_UDM_Q_USE) * cv;
                        sw_local += C_UDMI(cm, tm, ICP_UDM_SIGMA) * a2 * cv;
                        aw_local += a2 * cv;
                    }
                }
                end_c_loop(cm, tm)
            }
        }

#if !RP_HOST
        /* 关键修正：本算例为 2D 轴对称，UDF 的 C_VOLUME 返回的是
           1 弧度楔体积 (r*dA)，而 Fluent 物理体积/报告定义为
           2*pi*r*dA。用 ckpt 的 UDM7 场 + 网格独立反算已验证：
           sum(q*2*pi*r*dA)=10.061785 W (=Fluent report)，
           sum(q*r*dA)=1.601383 W (=原 UDF 值)，两者恰差 2*pi。
           不乘 2*pi 会把真实沉积功率低估 6.283 倍。 */
        plasma_power = TWO_PI * PRF_GRSUM1(p_local);
        plasma_power_dep = TWO_PI * PRF_GRSUM1(p_dep_local);
        {
            real sw = PRF_GRSUM1(sw_local);
            real aw = PRF_GRSUM1(aw_local);
            sigma_eff = (aw > 1.0e-30) ? sw / aw : SIGMA_LOW_TEMP;
            if (sigma_eff < SIGMA_LOW_TEMP) sigma_eff = SIGMA_LOW_TEMP;
        }
        tmax_plasma = PRF_GRHIGH1(tp_local);
        tmax_global = PRF_GRHIGH1(tg_local);
        uds0_max_plasma = PRF_GRHIGH1(u0_local);
        uds1_max_plasma = PRF_GRHIGH1(u1_local);
#endif

        /* ---------------- v1.2 能量闭合诊断 ---------------- */
#if !RP_HOST
        {
            Thread *ts, *tf;
            cell_t cs;
            face_t f;
            real ta_max = 0.0, tc_max = 0.0, tv = 0.0, vv = 0.0;
            real mt = 0.0, mm = 0.0, mn = 0.0;

            thread_loop_c(ts, d)
            {
                int zid = THREAD_ID(ts);
                if (zid != SOLID_AIR_ZONE_ID && zid != SOLID_COIL_ZONE_ID)
                    continue;
                begin_c_loop_int(cs, ts)
                {
                    real tt = C_T(cs, ts);
                    if (zid == SOLID_AIR_ZONE_ID)
                    {
                        if (tt > ta_max) ta_max = tt;
                        tv += tt * C_VOLUME(cs, ts);
                        vv += C_VOLUME(cs, ts);
                    }
                    else
                    {
                        if (tt > tc_max) tc_max = tt;
                    }
                }
                end_c_loop(cs, ts)
            }

            /* 出口焓流：mass-weighted 温度 × 流量（离线乘 cp 表得 W） */
            thread_loop_f(tf, d)
            {
                if (THREAD_ID(tf) != OUTLET_ZONE_ID)
                    continue;
                begin_f_loop_int(f, tf)
                {
                    real m = F_FLUX(f, tf);
                    mn += m;
                    if (m > 0.0)
                    {
                        mt += m * F_T(f, tf);
                        mm += m;
                    }
                }
                end_f_loop(f, tf)
            }

            tair_max  = PRF_GRHIGH1(ta_max);
            tcoil_max = PRF_GRHIGH1(tc_max);
            {
                real vg = PRF_GRSUM1(vv);
                real tg2 = PRF_GRSUM1(tv);
                tair_avg = (vg > 1.0e-30) ? (tg2 / vg) : 300.0;
            }
            {
                real mtg = PRF_GRSUM1(mt);
                real mmg = PRF_GRSUM1(mm);
                mdot_out = mmg;
                tout_mw  = (mmg > 1.0e-15) ? (mtg / mmg) : 300.0;
                mdot_net = PRF_GRSUM1(mn);
            }
            p_over_i2 = (coil_current > 1.0e-9)
                        ? plasma_power / (coil_current * coil_current) : 0.0;
        }
#endif
    }

    /* ================================================================
       追加段 C：电流闭环（每个 CONTROL_INTERVAL 迭代动作一次）
       ================================================================ */
#if !RP_HOST
    iter_index++;
    ctrl_counter++;

    if (ctrl_counter >= ctrl_interval)
    {
        ctrl_counter = 0;
        load_control_config();

        rise = tmax_plasma - tmax_prev;
        if (rise > dt_peak) dt_peak = rise;

        {

        /* E6 方案 D3：桌面论文 D3-2015-PST (Yu Minghao et al.) §2.4 + Fig.4
           P_c = ∫_plasma S_joule dV  （只统计 zone 23）
           ΔI^n = β (P / P_c^n - 1) I^n ;  I^{n+1} = I^n + ΔI^n
           β 三阶段（Fig.4 原样）：
             P_c^n <  P  且 P_c^n <  P_c^{n-1}  -> beta_low  = 0.0001
             P_c^n >= P  且 P_c^n >= P_c^{n-1}  -> beta_high = 1.0
             其余（趋势正在改善）               -> beta = 0.0
           稳态适配：D3 是瞬态每时间步更新，本算例是稳态迭代且
           P_c 随 UDS 场收敛单调上升，若原样照搬 beta 恒为 0、电流死锁。
           故冷态极低功率段改用温和爬升 ramp_cold，并在全段加：
             p_floor 防除零、|ΔI|<=max_rate*I 率限幅、I_MIN/I_MAX 硬限位。 */
        real Pc, dincr, Pt;
        int  in_deadband = 0;

        I_old = coil_current;
        Pt = TARGET_POWER_W;
        /* 温度保护优先级高于功率追踪：超过 T_SOFT 后线性下调功率设定，
           到 T_HARD 时降到 10%，给等离子体留出净冷却能力。 */
        if (temp_guard && t_hard > t_soft && tmax_plasma > t_soft)
        {
            real f = (t_hard - tmax_plasma) / (t_hard - t_soft);
            if (f < 0.1) f = 0.1;
            if (f > 1.0) f = 1.0;
            Pt *= f;
        }
        /* 温升速率前馈（可配置实验模式）。
           DERATE_MODE=0 与 E19 原版逐字等价：f=DT_SOFT/rise, Pt*=f*f, 0.05 地板。
           mode 1/2/3/4 对应任务书 4.2/4.3/4.4/4.5，均为单变量可回退。
           修改仅涉及保护逻辑，D3 控制律与所有冻结物理模型保持不变。 */
        derate_active = 0;
        derate_ratio  = 1.0;
        if (temp_guard && dt_soft > 1.0)
        {
            real dtr = rise;

            if (derate_mode >= 3)
            {
                /* 一阶低通：alpha=0.033 约 30 迭代步时间常数 */
                dt_filtered = dt_filter_alpha * dtr + (1.0 - dt_filter_alpha) * dt_filtered;
                dtr = dt_filtered;
            }
            if (derate_mode == 4)
            {
                /* 滞环：dT>DT_SOFT 进入，dT<0.8*DT_SOFT 退出，中间保持 */
                if (dtr > dt_soft) derate_state = 1;
                else if (dtr < hyst_exit_frac * dt_soft) derate_state = 0;
                if (derate_state) derate_active = 1;
            }
            else if (dtr > dt_soft)
            {
                derate_active = 1;
            }

            if (derate_active && dtr > 1.0e-9)
            {
                real f = dt_soft / dtr;
                if (f > 1.0) f = 1.0;
                if (f < 0.0) f = 0.0;
                derate_ratio = (derate_mode == 0) ? (f * f) : f;   /* 二次 vs 线性 */
                Pt *= derate_ratio;
                /* 原有独立超温保护已先行生效；功率地板只抬下限，不覆盖它 */
                if (derate_mode == 2 && Pt < power_floor_frac * TARGET_POWER_W)
                    Pt = power_floor_frac * TARGET_POWER_W;
                if (Pt < 0.05 * TARGET_POWER_W) Pt = 0.05 * TARGET_POWER_W;
            }
        }
        p_set_w = Pt;

        Pc = plasma_power;
        if (Pc < p_floor) Pc = p_floor;

        /* v1.2 功率死区：|P-Pt|/Pt < p_deadband 视为已到位，本步不改电流。
           没有这一条时，控制器会永远追最后一个百分点，I 单调爬升；
           那不是"控制需要"，只是噪声和 0.1% 误差被 β 放大。 */
        if (Pc >= p_ignite && Pt > 1.0)
        {
            real err = (Pc - Pt) / Pt;
            if (err < 0.0) err = -err;
            if (err < p_deadband)
                in_deadband = 1;
        }

        if (in_deadband)
        {
            beta  = 0.0;
            dincr = 0.0;
        }
        else if (Pc < p_ignite)
        {
            beta  = beta_cold;
            dincr = ramp_cold * I_old;
            /* v1.1/E1：冷态不许无限爬流（见 i_cold_max 注释） */
            if (I_old >= i_cold_max && dincr > 0.0) dincr = 0.0;
        }
        else
        {
            if (ctrl_mode == 1)
            {
                /* ===== v1.1-C：D3-2015-PST Fig.4 原样 =====
                   只有三个离散 beta，不做任何"一步到位"的逆解改写。
                   P_c <  P 且 P_c <  P_prev -> beta_low  (0.0001) 微步试探
                   P_c >= P 且 P_c >= P_prev -> beta_high (1.0)     重挫
                   其余                      -> beta = 0           本步不动 */
                if (Pc < Pt && Pc < p_prev)
                    beta = beta_low;
                else if (Pc >= Pt && Pc >= p_prev)
                    beta = beta_high;
                else
                    beta = (beta_zero_mode == 1 && Pc < Pt) ? beta_low : 0.0;
            }
            else
            {
                /* ===== 旧行为（v1.0~v1.1-b）：保留作对照 ===== */
                if (Pc < Pt && Pc < p_prev)
                    beta = beta_low;
                else if (Pc >= Pt && Pc >= p_prev)
                    beta = beta_high;
                else
                    beta = (Pc < Pt) ? beta_low : 0.0;

                /* beta_mode=1：P ∝ I^2 的精确逆解（一步拉回设定值）。
                   这正是"过激"的来源，文献没有这一项。ctrl_mode=1 时禁用。 */
                if (beta_mode == 1)
                    beta = 1.0 / (sqrt(Pt / Pc) + 1.0);
            }

            dincr = beta * (Pt / Pc - 1.0) * I_old;

            /* 升流温和、降流果断：点火/功率超标时能迅速回撤 */
            if (dincr >  max_rate * I_old)       dincr =  max_rate * I_old;
            if (dincr < -max_down_rate * I_old)  dincr = -max_down_rate * I_old;
        }

        /* E7：在 D3 控制律之上叠加温度保护（优先级高于功率追踪）
           1) 温升过快/超温：只允许降流，禁止继续增流；
           2) 功率超标：主动降流（即使 beta=0 也不许维持）；
           3) 温度未达阈值时控制完全照常工作，不会失效；
           4) 低功率段仍是温和爬升，不会一步推到 I_MAX。 */
        if (temp_guard)
        {
            /* 温度保护已通过 Pt 下调体现；这里只保留最后一道硬保险：
               温升速率超过 DT_LIMIT 或温度超过 T_HARD 时禁止升流，
               并在超硬限时强制降流。 */
            int danger = (rise > dt_limit) || (tmax_plasma > t_hard);
            if (danger && dincr > 0.0) dincr = 0.0;
            if (tmax_plasma > t_hard)
                dincr = -max_down_rate * I_old;
        }

        coil_current = I_old + dincr;
        p_prev = Pc;

        }

        if (coil_current > i_max_a) coil_current = i_max_a;
        if (coil_current < i_min_a) coil_current = i_min_a;
        /* 点火段：sigma 前馈硬限流优先级高于功率追踪 */
        if (sigma_guard && plasma_power >= p_set_w &&
            coil_current > i_ceiling)
            coil_current = i_ceiling;

        /* ============================================================
           E11 核心修正：线性场缩放
           UDS 方程（含 coil/plasma/air 三个源）对 A 线性，唯一非齐次
           驱动项是 coil 的 mu*Jc ∝ I。故 A(I_new) = A(I_old)*I_new/I_old
           在 sigma、速度场冻结时是同一方程的精确解。把它作为 Fluent
           下一次 UDS 求解的初值，控制器就能立刻影响 P ∝ I^2，
           不再受 UDS 全显式源项造成的上千迭代滞后拖累。
           不改方程、不改电导率表、不改洛伦兹力、不改频率。
           ============================================================ */
        if (field_follow && I_field_beg > 1.0e-9)
        {
            real scl = coil_current / I_field_beg;
            Thread *ts;
            cell_t cs;
            if (scl < scale_min) scl = scale_min;
            if (scl > scale_max) scl = scale_max;
            field_scale_last = scl;
            if (fabs(scl - 1.0) > 1.0e-8)
            {
                thread_loop_c(ts, d)
                {
                    begin_c_loop(cs, ts)
                    {
                        C_UDSI(cs, ts, 0) *= scl;
                        C_UDSI(cs, ts, 1) *= scl;
                    }
                    end_c_loop(cs, ts)
                }
            }
        }

        {
            FILE *fp = fopen("control_state.txt", "w");
            if (fp != NULL)
            {
                fprintf(fp, "%.6f %.6f %.6f\n",
                        coil_current, tmax_plasma, plasma_power);
                fclose(fp);
            }
        }

        dI = coil_current - I_old;
        dI_pct = (I_old > 1.0e-9) ? 100.0 * dI / I_old : 0.0;

        tmax_prev = tmax_plasma;
        ctrl_action++;

        /* v1.2：场分布快照（只在这些步数落盘，避免长跑产生上千个文件） */
        if (iter_index == 250 || iter_index == 500 || iter_index == 1000 ||
            iter_index == 2000 || (iter_index % 2000 == 0))
            icp_dump_profile(d, iter_index + iter_offset);

        {
            FILE *fp = fopen(LOG_FILE, (ctrl_action == 1) ? "w" : "a");
            if (fp != NULL)
            {
                if (ctrl_action == 1)
                {
                    fprintf(fp,
                        "iter,action,I_A,P_plasma_W,P_target_W,err_pct,"
                        "Tmax_global_K,Tmax_plasma_K,dT_K,dI_A,dI_pct,"
                        "UDS0max,UDS1max,dt_peak_K,beta,sigma_hot,I_ceiling_A,field_scale,sigma_eff,P_set_W,"
                        "dT_filtered,protection_active,derating_ratio,P_dep_W,beta_used,"
                        "Tair_max_K,Tair_avg_K,Tcoil_max_K,Tout_mw_K,mdot_out,P_over_I2,mdot_net\n");
                }
                fprintf(fp,
                    "%d,%d,%.6f,%.6f,%.3f,%.6f,%.4f,%.4f,%.6f,%.6f,%.6f,"
                    "%.6e,%.6e,%.6f,%.8f,%.6f,%.3f,%.6f,%.6f,%.3f,%.6f,%d,%.8f,%.6f,%.10f,"
                    "%.2f,%.2f,%.2f,%.2f,%.8f,%.6f,%.8f\n",
                    iter_index + iter_offset, ctrl_action, coil_current, plasma_power,
                    TARGET_POWER_W,
                    100.0 * (TARGET_POWER_W - plasma_power) / TARGET_POWER_W,
                    tmax_global, tmax_plasma, rise, dI, dI_pct,
                    uds0_max_plasma, uds1_max_plasma, dt_peak, beta,
                    sigma_hot, i_ceiling, field_scale_last,
                    sigma_eff, p_set_w, dt_filtered, derate_active, derate_ratio,
                    plasma_power_dep, beta,
                    tair_max, tair_avg, tcoil_max, tout_mw, mdot_out, p_over_i2,
                    mdot_net);
                fclose(fp);
            }
        }

        Message("[ICP_CTRL] it=%d act=%d I=%.3fA P=%.4fW Pdep=%.4fW err=%.2f%% "
                "Tg=%.1FK Tp=%.1FK dT=%.3fK dI=%.3fA(%.2f%%) sig=%.3f Iceil=%.1fA beta=%.6f "
                "Tair=%.0f/%.0f Tcoil=%.0f Tout=%.0f mdot=%.6f P/I2=%.3f\n",
                iter_index + iter_offset, ctrl_action, coil_current, plasma_power,
                plasma_power_dep,
                100.0 * (TARGET_POWER_W - plasma_power) / TARGET_POWER_W,
                tmax_global, tmax_plasma, rise, dI, dI_pct, sigma_hot, i_ceiling, beta,
                tair_max, tair_avg, tcoil_max, tout_mw, mdot_out, p_over_i2);
    }

    /* ================================================================
       追加段 D（2026-12-10 修复）：把本步控制器最终采用的电流写入 UDM5。
       必须在追加段 C 更新 coil_current 之后执行，保证：
         UDM5(云图/监视器) == control_log.csv 的 I_A == 求解实际所用电流
       ================================================================ */
    {
        Thread *tm;
        cell_t cm;
        thread_loop_c(tm, d)
        {
            begin_c_loop(cm, tm)
            {
                C_UDMI(cm, tm, ICP_UDM_I_COIL) = coil_current;
            }
            end_c_loop(cm, tm)
        }
    }
#endif
}


/* ============================================================
   Coil UDS0 source

   IMPORTANT:
   The previous fixed Ic = 350 A has been replaced by
   the dynamic coil_current.
   ============================================================ */

DEFINE_SOURCE(source_uds0_coil, c, t, dS, eqn)
{
    real source;

    real PI = 3.1415926;
    real miu = 1.2567e-6;
    real R = 0.004;

    real Ic;
    real Jc;

    real xc[ND_ND];

    C_CENTROID(xc, c, t);

    /* Dynamic current from power controller */
    Ic = coil_current;

    Jc = Ic / (PI * R * R);

    source =
        miu * Jc
        - C_UDMI(c, t, ICP_UDM_A_OVER_R2);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================ */

DEFINE_SOURCE(source_uds1_coil, c, t, dS, eqn)
{
    real source;

    source =
        -C_UDMI(c, t, ICP_UDM_B_OVER_R2);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   Plasma UDS0
   ============================================================ */

DEFINE_SOURCE(source_uds0_plasma, c, t, dS, eqn)
{
    real source;

    real miu = 1.2567e-6;
    real OMIGA = 10.68e6;

    real xc[ND_ND];

    real r;
    real u;
    real v;

    C_CENTROID(xc, c, t);

    r = xc[1];

    u = C_U(c, t);
    v = C_V(c, t);

    if (r < 1e-10)
        r = 1e-10;

    source =
        miu
        * C_UDMI(c, t, ICP_UDM_SIGMA)
        * OMIGA
        * C_UDSI(c, t, 1)

        - C_UDMI(c, t, ICP_UDM_A_OVER_R2)

        - miu
        * C_UDMI(c, t, ICP_UDM_SIGMA)
        *
        (
            u * C_UDMI(c, t, ICP_UDM_DA_DR)
            +
            v * C_UDMI(c, t, ICP_UDM_DA_DZ)
            +
            v * C_UDSI(c, t, 0) / r
            );

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================ */

DEFINE_SOURCE(source_uds1_plasma, c, t, dS, eqn)
{
    real source;

    real miu = 1.2567e-6;
    real OMIGA = 10.68e6;

    real xc[ND_ND];

    real r;
    real u;
    real v;

    C_CENTROID(xc, c, t);

    r = xc[1];

    u = C_U(c, t);
    v = C_V(c, t);

    if (r < 1e-10)
        r = 1e-10;

    source =
        -miu
        * C_UDMI(c, t, ICP_UDM_SIGMA)
        * OMIGA
        * C_UDSI(c, t, 0)

        - C_UDMI(c, t, ICP_UDM_B_OVER_R2)

        - miu
        * C_UDMI(c, t, ICP_UDM_SIGMA)
        *
        (
            u * C_UDMI(c, t, ICP_UDM_DB_DR)
            +
            v * C_UDMI(c, t, ICP_UDM_DB_DZ)
            +
            v * C_UDSI(c, t, 1) / r
            );

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================ */

DEFINE_SOURCE(source_uds0_air, c, t, dS, eqn)
{
    real source;

    source =
        -C_UDMI(c, t, ICP_UDM_A_OVER_R2);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================ */

DEFINE_SOURCE(source_uds1_air, c, t, dS, eqn)
{
    real source;

    source =
        -C_UDMI(c, t, ICP_UDM_B_OVER_R2);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================ */

DEFINE_SOURCE(z_potential_Vector, c, t, dS, eqn)
{
    real source;

    source =
        C_UDMI(c, t, ICP_UDM_FZ);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================ */

DEFINE_SOURCE(r_potential_Vector, c, t, dS, eqn)
{
    real source;

    source =
        C_UDMI(c, t, ICP_UDM_FR);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   Joule heating source
   ============================================================ */

DEFINE_SOURCE(energy_Joule, c, t, dS, eqn)
{
    real source;

    /* 能量方程取数值松弛源；稳态与 UDM7 精确相等 */
    source =
        C_UDMI(c, t, ICP_UDM_Q_USE);

    dS[eqn] = 0.0;

    return source;
}

/* ============================================================
   v1.0 新增 C：UDS / UDM 命名（P1-3）
   在 Fluent 里手动 Execute On Demand 一次，控制台和结果云图
   就会显示可读名字，而不是 uds-0 / udm-5。
   ============================================================ */

DEFINE_ON_DEMAND(icp_name_fields)
{
#if !RP_HOST
    int i;
    static const char *udm_names[21] = {
        "sigma_S_per_m",     /* 0  */
        "dA_dx_axial",       /* 1  = ∂a/∂x（轴向），旧名 dA_dr 是错的 */
        "dA_dy_radial",      /* 2  = ∂a/∂y（径向），旧名 dA_dz 是错的 */
        "dB_dx_axial",       /* 3  */
        "dB_dy_radial",      /* 4  */
        "I_coil_A",          /* 5  */
        "A2_abs2",           /* 6  */
        "q_Joule_W_per_m3",  /* 7  */
        "F_r_N_per_m3",      /* 8  */
        "F_z_N_per_m3",      /* 9  */
        "A_over_r2",         /* 10 */
        "B_over_r2",         /* 11 */
        "E_re_V_per_m",      /* 12 */
        "E_im_V_per_m",      /* 13 */
        "J_re_A_per_m2",     /* 14 */
        "J_im_A_per_m2",     /* 15 */
        "Bz_re_T",           /* 16 */
        "Bz_im_T",           /* 17 */
        "Br_re_T",           /* 18 */
        "Br_im_T",           /* 19 */
        "q_used_W_per_m3"    /* 20 */
    };

    if (n_uds >= 2)
    {
        Set_User_Scalar_Name(0, "A_theta_re");
        Set_User_Scalar_Name(1, "A_theta_im");
    }
    for (i = 0; i < 21 && i < n_udm; i++)
        Set_User_Memory_Name(i, (char *)udm_names[i]);

    Message("ICP v1.1: UDS/UDM 名称已设置（uds=%d, udm=%d）\n", n_uds, n_udm);
#endif
}


/* ============================================================
   v1.1 / E2：点火种子

   为什么需要它：
     去掉 sigma 地板后，300 K 空气的 sigma=2.23e-8 S/m，感应焦耳热
     只有 ~1 W 量级。单温平衡模型里没有"击穿"这一物理过程（没有
     电子温度、没有电离动力学），所以模型自己永远点不着——这是
     单温模型的固有边界，不是 bug。

     工程上的标准做法：给一个初始高温种子（相当于实际装置里的
     引燃/预电离），让 sigma 进入真实表的高电导支，之后由
     sigma(T) 的正反馈自行维持。注意：
       · 这里改的是"初始场"，不是每一步强行指定温度；
       · 迭代开始后温度完全由能量方程决定，种子会被对流/导热自然
         冲掉或维持，不存在"人为指定温度显示"；
       · 种子温度必须能被后续能量收支解释，否则它会自己熄灭——
         这正是判断结果可信与否的依据。

   用法：读 case+dat 之后，在 Fluent 里 Execute On Demand 一次
         "icp_ignite_seed"，再开始 iterate。
   ============================================================ */

DEFINE_ON_DEMAND(icp_ignite_seed)
{
#if !RP_HOST
    Domain *d;

    if (!Data_Valid_P())
    {
        Message("[ICP_SEED] 数据尚未有效，先读 case+dat 再执行\n");
        return;
    }

    d = Get_Domain(1);
    icp_apply_seed(d);   /* 与 ignite.flag 触发路径共用同一份实现 */
#endif
}


/* ============================================================
   v1.1：功率真实性报告（Execute On Demand）

   把"到底有多少功率、来自哪些单元"一次打印清楚，用于和
   Fluent Report Definition 交叉核验，不依赖 control_log.csv。
   ============================================================ */

DEFINE_ON_DEMAND(icp_power_report)
{
#if !RP_HOST
    Domain *d;
    Thread *t;
    cell_t c;
    real v_sum = 0.0, p_raw = 0.0, p_use = 0.0;
    real p_hot = 0.0, p_cold = 0.0;
    real tmin = 1.0e30, tmax = 0.0, tv = 0.0;
    real sig_min = 1.0e30, sig_max = 0.0;
    int n_cells = 0, n_hot = 0;

    if (!Data_Valid_P())
    {
        Message("[ICP_POWER] 数据尚未有效\n");
        return;
    }

    d = Get_Domain(1);

    thread_loop_c(t, d)
    {
        if (THREAD_ID(t) != PLASMA_ZONE_ID) continue;

        begin_c_loop_int(c, t)
        {
            real T = C_T(c, t);
            real V = C_VOLUME(c, t);
            real sig = C_UDMI(c, t, ICP_UDM_SIGMA);
            real q7 = C_UDMI(c, t, ICP_UDM_Q_JOULE);
            real q20 = C_UDMI(c, t, ICP_UDM_Q_USE);

            n_cells++;
            v_sum += V;
            tv += T * V;
            p_raw += q7 * V;
            p_use += q20 * V;
            if (T > 4550.0) { n_hot++; p_hot += q7 * V; }
            else             { p_cold += q7 * V; }
            if (T < tmin) tmin = T;
            if (T > tmax) tmax = T;
            if (sig < sig_min) sig_min = sig;
            if (sig > sig_max) sig_max = sig;
        }
        end_c_loop_int(c, t)
    }

    n_cells = PRF_GRSUM1(n_cells);
    n_hot   = PRF_GRSUM1(n_hot);
    v_sum   = PRF_GRSUM1(v_sum);
    tv      = PRF_GRSUM1(tv);
    p_raw   = PRF_GRSUM1(p_raw);
    p_use   = PRF_GRSUM1(p_use);
    p_hot   = PRF_GRSUM1(p_hot);
    p_cold  = PRF_GRSUM1(p_cold);
    tmin    = PRF_GRLOW1(tmin);
    tmax    = PRF_GRHIGH1(tmax);
    sig_min = PRF_GRLOW1(sig_min);
    sig_max = PRF_GRHIGH1(sig_max);

    Message("\n[ICP_POWER] ===== plasma 区(zone %d) 功率审计 =====\n", PLASMA_ZONE_ID);
    Message("[ICP_POWER] cells=%d  V=%.6e m3  (x2pi = %.6e m3)\n",
            n_cells, v_sum, TWO_PI * v_sum);
    Message("[ICP_POWER] T: min=%.1f  volmean=%.1f  max=%.1f K\n",
            tmin, (v_sum > 0.0) ? tv / v_sum : 0.0, tmax);
    Message("[ICP_POWER] sigma: min=%.4e  max=%.4e S/m  (T>4550K 的单元 %d 个)\n",
            sig_min, sig_max, n_hot);
    Message("[ICP_POWER] P_raw  = 2pi*sum(q7*V)  = %.4f W\n", TWO_PI * p_raw);
    Message("[ICP_POWER] P_used = 2pi*sum(q20*V) = %.4f W\n", TWO_PI * p_use);
    Message("[ICP_POWER]   T>4550K 贡献 = %.4f W (%.4f%%)\n",
            TWO_PI * p_hot, (p_raw > 0.0) ? 100.0 * p_hot / p_raw : 0.0);
    Message("[ICP_POWER]   T<=4550K 贡献 = %.4f W (%.4f%%)\n",
            TWO_PI * p_cold, (p_raw > 0.0) ? 100.0 * p_cold / p_raw : 0.0);
    Message("[ICP_POWER] 控制器内部: I=%.3f A  P=%.4f W  Tmax_plasma=%.1f K\n",
            coil_current, plasma_power, tmax_plasma);
    Message("[ICP_POWER] =========================================\n\n");
#endif
}
