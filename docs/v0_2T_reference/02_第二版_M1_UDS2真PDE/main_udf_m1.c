#include "udf.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
extern real m1_update_state(cell_t c, Thread *t);
extern void m1_ensure_config(void);
#define M1_KB 1.380649e-23

/* ============================================================
   External conductivity function
   ============================================================ */
extern real air_electrical_conductivity_0_1atm(real temp);

/* ============================================================
   电流闭环控制 —— 公共定义（E2/E3/E4/E5 共用）
   物理模型、UDS 方程、洛伦兹力、电导率表、频率一律不改
   ============================================================ */
#define TARGET_POWER_W      30000.0
#define PLASMA_ZONE_ID      23
#define INITIAL_CURRENT_A   350.0
#define I_MIN_A             100.0
#define I_MAX_A             2000.0
#define LOG_FILE            "control_log.csv"
#define CONFIG_FILE         "control_config.txt"
/* 沿用原算例的电导率模型参数，值一字未改 */
#define SIGMA_SWITCH_T      4550.0
#define SIGMA_LOW_TEMP      1.0
#define TWO_PI             6.283185307179586  /* 2*pi：轴对称体积换算，勿用局部 PI */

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
static real tmax_plasma        = 300.0;
static real tmax_global        = 300.0;
static real tmax_prev          = 300.0;
static real p_prev             = 0.0;
static real rise               = 0.0;
static real beta               = 0.0;
static real dt_peak            = 0.0;
/* ==== 本轮新增：保护逻辑实验开关（DERATE_MODE=0 时为 E19 原版） ==== */
static int   derate_mode      = 0;      /* 0=二次(原版) 1=线性 2=线性+功率地板 3=低通滤波+线性 4=滞环+滤波+线性 */
static real  dt_filter_alpha  = 0.033;  /* 任务书 4.4：约 30 迭代步时间常数 */
static real  dt_filtered      = 0.0;
static int   derate_state     = 0;      /* 滞环状态（任务书 4.5） */
static real  power_floor_frac = 0.85;   /* 任务书 4.3：0.85 待验证工程参数 */
static real  hyst_exit_frac   = 0.8;    /* 任务书 4.5：低于 0.8*DT_SOFT 退出 */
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
static int  te_seeded          = 0;   /* Gate E 前置：φ 场首迭代播种标志 */
static real te_seed_mult       = 1.0; /* Gate C：播种 Te = TE_SEED_MULT * Th */
static int  iter_offset        = 0;   /* 断点续跑时的绝对迭代号偏移 */
static int  sigma_guard       = 0;      /* sigma(T) 正反馈前馈限流开关（可热切换） */
static real i_sigma_ref       = 8000.0; /* sigma=1 时允许的最大电流 A */
static real sigma_t_margin    = 150.0;  /* 预判温度余量 K */
static real sigma_hot         = 1.0;
static real i_ceiling         = 0.0;
/* f10 收支诊断（2026-11-28）：气体实际接收功率与电子内能总量（2π 口径） */
static real qeh_recv_w        = 0.0;  /* ∫(K·phi−H·Th)dV·2π  [W] */
static real ue_electron       = 0.0;  /* ∫0.6·ρ·phi·dV·2π     [J] */
static real t_derate_soft     = 4200.0; /* 温度降额起点 K（保护优先于功率追踪） */
static real t_derate_band     = 500.0;  /* 降额带宽 K */
/* E11：线性场缩放（UDS 方程对线圈电流线性） */
static int  field_follow      = 1;
static real scale_min         = 0.05;
static real scale_max         = 20.0;
static real field_scale_last  = 1.0;
static int  beta_mode         = 1;      /* 1=稳态二次对象自适应 beta, 0=Fig.4 常数 */
static real sigma_eff         = 1.0;    /* |A|^2 加权有效电导率 */
static real p_set_w           = 30000.0;/* 温度保护后的实际功率设定 */
static real dt_soft           = 120.0;  /* 允许的单迭代温升 K，超出即降功率 */
static real q_growth          = 1.25;   /* 能量源单迭代最大增幅倍数 */
static int  q_limit_on        = 1;      /* 局部热源限幅开关 */

/* 运行时可调参数：缺省值即编译默认，读取同目录 control_config.txt 覆盖 */
static real Kp            = 0.02;    /* 比例增益（每控制动作） */
static real max_rate      = 0.05;    /* 单次动作最大相对变流幅度 */
static real p_floor       = 1.0;     /* 平方根反馈的功率下限 W */
static real t_soft        = 10000.0; /* 温度软上限 K */
static real t_hard        = 15000.0; /* 温度硬上限 K */
static real dt_limit      = 20.0;    /* 单控制周期允许温升 K */
static int  ctrl_interval = 1;       /* 控制周期（迭代数）：D3 原文每时间步更新 */
static int  temp_guard    = 0;       /* 温度保护开关 */
/* 运行时可调：点火后 sigma 跃升会使功率暴涨，需要比升流更快的降流能力 */
static real i_max_a       = I_MAX_A;
static real i_min_a       = I_MIN_A;
static real max_down_rate = 0.20;    /* 单次降流上限（相对当前电流） */

/* D3（桌面 D3-2015-PST 论文，§2.4 + Fig.4）控制参数 */
static real beta_low      = 0.0001;  /* Fig.4 左上分支 */
static real beta_high     = 1.0;     /* Fig.4 中下分支 */
static real beta_cold     = 0.0001;  /* 冷态点火段 β（稳态适配） */
static real ramp_cold     = 0.005;   /* 冷态温和爬升率（每动作） */
static real p_ignite      = 10.0;    /* 退出冷态点火段的功率阈值 W */

/* ------------------------------------------------------------
   参数热加载：改 control_config.txt 即可调参，无需重编译 UDF
   格式：每行 "KEY VALUE"，# 开头为注释，缺文件则用编译默认值
   ------------------------------------------------------------ */
static void load_control_config(void)
{
#if !RP_HOST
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
        else if (strcmp(key, "TE_SEED_MULT") == 0)     te_seed_mult = v;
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
#endif
}



/* ============================================================
   DEFINE_ADJUST
   ============================================================ */

DEFINE_ADJUST(my_adjust, d)
{
#if !RP_HOST
    real I_field_beg;   /* 本次 ADJUST 开始时场对应的线圈电流 */
    /* Gate C：config 必须在 φ 播种前就位（TE_SEED_MULT 等参数） */
    load_control_config();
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
    /* Gate E 前置修复（2026-11-28）：DEFINE_INIT 在 standard_initialize 中
       不触发（Gate B 实测 φ 场恒 0），电子能量方程从 Te=0 冷启动会引发
       Qeh/Sinel 冲击 → Tg 冲顶 25000 K → 电流保护振荡（Gate A X14 实证）。
       此处在首次 ADJUST 检测 φ 场是否仍为全零（dat 无 UDS2 场即全零），
       若是，用 LTE 检查点的 Th 场换算 φ = 2.5 ne kB Th / rho 播种，
       与 init_te_m1 逐字一致。 */
    if (!te_seeded)
    {
        Thread *ti;
        cell_t ci;
        int all_zero = 1;
        thread_loop_c(ti, d)
        {
            begin_c_loop(ci, ti)
            {
                real ph = C_UDSI(ci, ti, 2);
                if (ph > 1.0e-12 || ph < -1.0e-12)
                {
                    all_zero = 0;
                    break;
                }
            }
            end_c_loop(ci, ti)
            if (!all_zero) break;
        }
        if (all_zero)
        {
            thread_loop_c(ti, d)
            {
                begin_c_loop(ci, ti)
                {
                    real Th = C_T(ci, ti);
                    real ne, rho;
                    C_UDMI(ci, ti, 21) = Th;
                    m1_update_state(ci, ti);
                    ne = C_UDMI(ci, ti, 23);
                    rho = C_R(ci, ti);
                    if (!(ne > 1.0) || ne != ne) ne = 1.0;
                    if (!(rho > 1e-12) || rho != rho) rho = 1.0;
                    C_UDSI(ci, ti, 2) = 2.5 * ne * M1_KB * Th * te_seed_mult / rho;
                }
                end_c_loop(ci, ti)
            }
        }
        te_seeded = 1;
    }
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
               Electrical conductivity

               T < 4550 K:
                   sigma = 1 S/m

               T >= 4550 K:
                   sigma = conductivity table
               ================================================= */

            {
    /* M1: sigma = sigma(Te,Th,ne), computed once in ADJUST. */
    real sig_m1 = m1_update_state(c, t);
    C_UDMI(c, t, 0) = sig_m1;
}


            /* =================================================
               UDS gradients
               ================================================= */

            C_UDMI(c, t, 1) = safe_udsg(c, t, 0, 0); /* ax */
            C_UDMI(c, t, 2) = safe_udsg(c, t, 0, 1); /* ay */

            C_UDMI(c, t, 3) = safe_udsg(c, t, 1, 0); /* bx */
            C_UDMI(c, t, 4) = safe_udsg(c, t, 1, 1); /* by */


            /* =================================================
               A real/imaginary magnitude
               ================================================= */

            C_UDMI(c, t, 6) =
                C_UDSI(c, t, 0) * C_UDSI(c, t, 0)
                + C_UDSI(c, t, 1) * C_UDSI(c, t, 1);


            /* =================================================
               Joule heating density

               q = 0.5 * omega^2 * sigma * (A^2 + B^2)
               ================================================= */

            /* UDM7 = 精确 q_J，用于功率积分与 D3 控制律（不平滑）。
               UDM20 = 能量方程实际使用的热源，限制单迭代局部增幅，
               抑制 sigma(T) 正反馈导致的单步温度爆跳。稳态两者相等。 */
            {
                real q_raw = 0.5 * OMIGA * OMIGA
                           * C_UDMI(c, t, 0) * C_UDMI(c, t, 6);
                real q_old = C_UDMI(c, t, 20);
                real q_use = q_raw;

                C_UDMI(c, t, 7) = q_raw;
                if (q_limit_on && q_old > 0.0 && q_raw > q_old * q_growth)
                    q_use = q_old * q_growth;
                C_UDMI(c, t, 20) = q_use;
            }


            /* =================================================
               Lorentz force
               ================================================= */

            C_UDMI(c, t, 8) =
                -0.5
                * OMIGA
                * C_UDMI(c, t, 0)
                *
                (
                    C_UDSI(c, t, 0)
                    * safe_udsg(c, t, 1, 1)
                    -
                    C_UDSI(c, t, 1)
                    * safe_udsg(c, t, 0, 1)
                    );


            C_UDMI(c, t, 9) =
                -0.5
                * OMIGA
                * C_UDMI(c, t, 0)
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

            C_UDMI(c, t, 10) =
                C_UDSI(c, t, 0) / (r * r);

            C_UDMI(c, t, 11) =
                C_UDSI(c, t, 1) / (r * r);


            /* =================================================
               Electric field
               ================================================= */

            C_UDMI(c, t, 12) =
                OMIGA * C_UDSI(c, t, 1);

            C_UDMI(c, t, 13) =
                -OMIGA * C_UDSI(c, t, 0);


            /* =================================================
               Current density
               ================================================= */

            C_UDMI(c, t, 14) =
                C_UDMI(c, t, 0)
                * C_UDMI(c, t, 12);

            C_UDMI(c, t, 15) =
                C_UDMI(c, t, 0)
                * C_UDMI(c, t, 13);


            /* =================================================
               Bz
               ================================================= */

            C_UDMI(c, t, 16) =
                C_UDSI(c, t, 0) / r
                + safe_udsg(c, t, 0, 1);

            C_UDMI(c, t, 17) =
                C_UDSI(c, t, 1) / r
                + safe_udsg(c, t, 1, 1);


            /* =================================================
               Br
               ================================================= */

            C_UDMI(c, t, 18) =
                -safe_udsg(c, t, 0, 0);

            C_UDMI(c, t, 19) =
                -safe_udsg(c, t, 1, 0);

        }

        end_c_loop(c, t)
    }

    /* ================================================================
       追加段 A：把当前电流写入 UDM5（纯监测，不改物理）
       ================================================================ */
    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            C_UDMI(c, t, 5) = coil_current;
        }
        end_c_loop(c, t)
    }

    /* ================================================================
       追加段 B：只统计 plasma 区(zone 23)的焦耳热积分与温度/UDS 极值
       注意：C_VOLUME 在 2D 轴对称下已含 2*pi*r，不能再乘
       ================================================================ */
    {
        Thread *tm;
        cell_t cm;

        real p_local = 0.0;
        real sw_local = 0.0;   /* sum(sigma*|A|^2*V) */
        real aw_local = 0.0;   /* sum(|A|^2*V)       */
        real tp_local = 0.0;
        real tg_local = 0.0;
        real u0_local = 0.0;
        real u1_local = 0.0;
        /* f10 收支诊断（2026-11-28）：口径统一后电子源+气体源=qJ 理论闭合，
           但 phi 欠松弛惰性可造成动态分流（气体接收 < qJ，差额存入电子内能）。
           逐 act 积分气体实际接收与电子内能总量，配合日志差分定位能量缺口。 */
        real qeh_local = 0.0;  /* sum((K*phi - H*Th)*V) 气体实际接收 */
        real ue_local  = 0.0;  /* sum(0.6*rho*phi*V)    电子内能总量 */

        thread_loop_c(tm, d)
        {
            real tg = 0.0;

            begin_c_loop(cm, tm)
            {
                if (C_T(cm, tm) > tg)
                    tg = C_T(cm, tm);
            }
            end_c_loop(cm, tm)

            if (tg > tg_local)
                tg_local = tg;

            if (THREAD_ID(tm) == PLASMA_ZONE_ID)
            {
                begin_c_loop(cm, tm)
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
                        real a2 = C_UDMI(cm, tm, 6);
                        p_local  += C_UDMI(cm, tm, 7) * cv;
                        sw_local += C_UDMI(cm, tm, 0) * a2 * cv;
                        aw_local += a2 * cv;
                        /* f10 收支诊断：与 energy_Joule 完全相同的瞬时线性式 */
                        {
                            real Hh  = C_UDMI(cm, tm, 25);
                            real ne_ = C_UDMI(cm, tm, 23);
                            real rr  = C_R(cm, tm);
                            real pp  = C_UDSI(cm, tm, 2);
                            real Thh = C_T(cm, tm);
                            if (!(Hh > 0.0) || Hh != Hh) Hh = 0.0;
                            if (!(ne_ > 1.0) || ne_ != ne_) ne_ = 1.0;
                            if (!(rr > 1e-12) || rr != rr) rr = 1.0;
                            if (!(pp == pp)) pp = 0.0;
                            qeh_local += (Hh * rr / (2.5 * ne_ * 1.380649e-23)) * pp * cv
                                       - Hh * Thh * cv;
                            ue_local  += 0.6 * rr * pp * cv;
                        }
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
        /* f10 收支诊断归总（与 plasma_power 同口径 2π） */
        qeh_recv_w = TWO_PI * PRF_GRSUM1(qeh_local);
        ue_electron = TWO_PI * PRF_GRSUM1(ue_local);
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

        if (Pc < p_ignite)
        {
            beta  = beta_cold;
            dincr = ramp_cold * I_old;
        }
        else
        {
            if (Pc <  Pt && Pc <  p_prev)
                beta = beta_low;
            else if (Pc >= Pt && Pc >= p_prev)
                beta = beta_high;
            else
            {
                /* Fig.4 第三分支原为 beta=0（瞬态"趋势正在改善"则不动）。
                   本算例是稳态迭代，Pc 随 UDS 场收敛单调上升并非真正
                   趋近目标，照搬会使电流永久冻结。稳态适配：该分支在
                   未达标时改用 beta_low 继续推进，公式与 beta 取值不变。 */
                beta = (Pc < Pt) ? beta_low : 0.0;
            }

            /* D3 稳态适配：被控对象 P ∝ I^2（线性场缩放后成立）。
               取 beta = 1/(sqrt(Pt/Pc)+1)，代入 D3 原式
               ΔI = beta*(Pt/Pc-1)*I 后恒等于精确对象逆
               I_new = I*sqrt(Pt/Pc)，一步即可把 P 拉回设定值。
               beta_mode=0 时保留 Fig.4 常数 beta 作对照。 */
            if (beta_mode == 1)
                beta = 1.0 / (sqrt(Pt / Pc) + 1.0);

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
                        "dT_filtered,protection_active,derating_ratio\n");
                }
                fprintf(fp,
                    "%d,%d,%.6f,%.6f,%.3f,%.6f,%.4f,%.4f,%.6f,%.6f,%.6f,"
                    "%.6e,%.6e,%.6f,%.8f,%.6f,%.3f,%.6f,%.6f,%.3f,%.6f,%d,%.8f\n",
                    iter_index + iter_offset, ctrl_action, coil_current, plasma_power,
                    TARGET_POWER_W,
                    100.0 * (TARGET_POWER_W - plasma_power) / TARGET_POWER_W,
                    tmax_global, tmax_plasma, rise, dI, dI_pct,
                    uds0_max_plasma, uds1_max_plasma, dt_peak, beta,
                    sigma_hot, i_ceiling, field_scale_last,
                    sigma_eff, p_set_w, dt_filtered, derate_active, derate_ratio);
                fclose(fp);
            }
        }

        Message("[ICP_CTRL] it=%d act=%d I=%.3fA P=%.4fW err=%.2f%% "
                "Tg=%.1FK Tp=%.1FK dT=%.3fK dI=%.3fA(%.2f%%) sig=%.3f Iceil=%.1fA "
                "Qg=%.4eW Ue=%.5eJ\n",
                iter_index + iter_offset, ctrl_action, coil_current, plasma_power,
                100.0 * (TARGET_POWER_W - plasma_power) / TARGET_POWER_W,
                tmax_global, tmax_plasma, rise, dI, dI_pct, sigma_hot, i_ceiling,
                qeh_recv_w, ue_electron);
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
        - C_UDMI(c, t, 10);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================ */

DEFINE_SOURCE(source_uds1_coil, c, t, dS, eqn)
{
    real source;

    source =
        -C_UDMI(c, t, 11);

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
        * C_UDMI(c, t, 0)
        * OMIGA
        * C_UDSI(c, t, 1)

        - C_UDMI(c, t, 10)

        - miu
        * C_UDMI(c, t, 0)
        *
        (
            u * C_UDMI(c, t, 1)
            +
            v * C_UDMI(c, t, 2)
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
        * C_UDMI(c, t, 0)
        * OMIGA
        * C_UDSI(c, t, 0)

        - C_UDMI(c, t, 11)

        - miu
        * C_UDMI(c, t, 0)
        *
        (
            u * C_UDMI(c, t, 3)
            +
            v * C_UDMI(c, t, 4)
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
        -C_UDMI(c, t, 10);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================ */

DEFINE_SOURCE(source_uds1_air, c, t, dS, eqn)
{
    real source;

    source =
        -C_UDMI(c, t, 11);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================ */

DEFINE_SOURCE(z_potential_Vector, c, t, dS, eqn)
{
    real source;

    source =
        C_UDMI(c, t, 9);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================ */

DEFINE_SOURCE(r_potential_Vector, c, t, dS, eqn)
{
    real source;

    source =
        C_UDMI(c, t, 8);

    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   Joule heating source
   ============================================================ */

DEFINE_SOURCE(energy_Joule, c, t, dS, eqn)
{
    real source;
    real H, ne, rho, phi, Th, K;

    /* 能量方程取数值松弛源；稳态与 UDM7 精确相等 */
    /* M1: heavy phase receives Qeh only.
 * Sinel is an external electron-system sink and must NOT be added to heavy phase.
 * Raw Joule heat must NOT be added again here. */
    /* Gate E 口径统一（2026-11-28）：f8 长跑暴露 Tg 缓降漂移
       （8893->6221K），首要嫌疑是 Qeh 两端口径不一致——电子方程
       （src_electron_m1）用瞬时线性 Qeh_phi=K*phi-H*Th，气体方程
       却读 UDM22（ADJUST 滤波滞后值），瞬态收支不对称。
       现气体侧改用与电子方程完全相同的瞬时线性形式，
       两侧逐格、每迭代严格守恒（Qeh 从 phi 流入 Th，
       能量只在电子池与气体池间转移，不凭空产生/消失）。
       UDM22 保留作诊断对照（不再作为源）。 */
    H = C_UDMI(c, t, 25);
    ne = C_UDMI(c, t, 23);
    rho = C_R(c, t);
    phi = C_UDSI(c, t, 2);
    Th = C_T(c, t);
    if (!(H > 0.0) || H != H) H = 0.0;
    if (!(ne > 1.0) || ne != ne) ne = 1.0;
    if (!(rho > 1e-12) || rho != rho) rho = 1.0;
    if (!(phi == phi)) phi = 0.0;
    K = H * rho / (2.5 * ne * M1_KB);
    source = K * phi - H * Th;

    /* 隐式线性化：dS/dT = -H（∂Qeh/∂Th = -H）。压力基分离求解器
       能量方程以 T 为因变量，dS 按 ∂S/∂T 给。 */
    dS[eqn] = (H > 0.0 && H == H) ? -H : 0.0;

    return source;
}
