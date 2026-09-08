#include "udf.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

/* ============================================================
   3coil / E19 精简版 UDF —— 核心物理 + D3 功率闭环
   保留：磁矢势 UDS 源项、焦耳热 2pi 修正、洛伦兹力、物性查表、
         D3 自适应 beta 控制、场线性缩放、梯度安全读取、热加载配置
   删除：DERATE_MODE 0-4 实验开关、sigma 前馈限流、滞环/低通滤波、
         过多诊断字段（日志保留 12 列核心量）
   目标功率 30000 W；plasma 区 ID 23（replace_mesh 自动映射）
   ============================================================ */
extern real air_electrical_conductivity_0_1atm(real temp);

#define TARGET_POWER_W 30000.0
#define PLASMA_ZONE_ID 23
#define I_MIN_A 100.0
#define I_MAX_A 2000.0
#define SIGMA_SWITCH_T 4550.0
#define SIGMA_LOW_TEMP 1.0
#define TWO_PI 6.283185307179586
#define OMIGA 10.68e6
#define Q_GROWTH 1.12   /* 单步热源增幅上限，防 sigma 正反馈爆燃 */

/* 梯度安全读取：首迭代 UDS 梯度未分配时返回 0，避免 SIGSEGV */
static real safe_udsg(cell_t c, Thread *t, int uds, int dir)
{
#if !RP_HOST
    Svar sv = SV_UDSI_G(uds);
    real *g;
    if (t == NULL || !SV_ALLOCATED_P(t, sv)) return 0.0;
    g = (real *)C_STORAGE_R_NV(c, t, sv);
    return (g != NULL) ? g[dir] : 0.0;
#else
    return 0.0;
#endif
}

/* 控制器状态（DLL 静态变量，重启从 control_state.txt 恢复） */
static real coil_current = 350.0;
static real plasma_power = 0.0;
static real tmax_plasma = 300.0;
static real tmax_prev = 300.0;
static real p_prev = 0.0;
static real sigma_eff = 1.0;
static real beta = 0.0;
static int  iter_index = 0;
static int  state_loaded = 0;
static int  iter_offset = 0;

/* 热加载参数（control_config.txt，缺省即编译默认） */
static real Kp = 0.02, max_rate = 0.05, max_down_rate = 0.20;
static real p_floor = 1.0, ramp_cold = 0.02, p_ignite = 10.0;
static real beta_low = 0.0001, beta_high = 1.0, beta_cold = 0.0001;
static real i_min_a = I_MIN_A, i_max_a = I_MAX_A;
static int  beta_mode = 1, field_follow = 1;
static real scale_min = 0.05, scale_max = 20.0, field_scale_last = 1.0;
static real p_target = 30000.0;   /* 运行时可调目标功率（点火过驱动用） */
/* 点火辅助：高斯热源种子（前 N 步叠加，之后线性退出） */
static int   ignition_assist = 0;
static real  ignition_power   = 5000.0;   /* W, 种子热源总功率 */
static real  ignition_steps   = 2000.0;   /* 退出步数 */
static real  gauss_xc = 0.065;             /* 线圈中心 x (m) */
static real  gauss_rc = 0.020;             /* 径向中心 r (m) */
static real  gauss_sx = 0.025;             /* 轴向 sigma (m) */
static real  gauss_sr = 0.012;             /* 径向 sigma (m) */
static real  patch_steps = 50.0;            /* 前 N 步强制 patch T=10000K */
static real  patch_temp = 10000.0;          /* patch 温度 K */

static void load_control_config(void)
{
#if !RP_HOST
    FILE *fp = fopen("control_config.txt", "r");
    char line[256], key[64];
    real v;
    if (!fp) return;
    while (fgets(line, sizeof(line), fp))
    {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
        if (sscanf(line, "%63s %lf", key, &v) != 2) continue;
        if      (strcmp(key,"KP")==0)            Kp = v;
        else if (strcmp(key,"MAX_RATE")==0)      max_rate = v;
        else if (strcmp(key,"MAX_DOWN_RATE")==0) max_down_rate = v;
        else if (strcmp(key,"P_FLOOR")==0)       p_floor = v;
        else if (strcmp(key,"RAMP_COLD")==0)     ramp_cold = v;
        else if (strcmp(key,"P_IGNITE")==0)      p_ignite = v;
        else if (strcmp(key,"BETA_LOW")==0)      beta_low = v;
        else if (strcmp(key,"BETA_HIGH")==0)     beta_high = v;
        else if (strcmp(key,"BETA_COLD")==0)     beta_cold = v;
        else if (strcmp(key,"BETA_MODE")==0)     beta_mode = (int)v;
        else if (strcmp(key,"I_MIN_A")==0)       i_min_a = v;
        else if (strcmp(key,"I_MAX_A")==0)       i_max_a = v;
        else if (strcmp(key,"FIELD_FOLLOW")==0)  field_follow = (int)v;
        else if (strcmp(key,"SCALE_MIN")==0)     scale_min = v;
        else if (strcmp(key,"SCALE_MAX")==0)     scale_max = v;
        else if (strcmp(key,"ITER_OFFSET")==0)   iter_offset = (int)v;
        else if (strcmp(key,"IGNITION_ASSIST")==0) ignition_assist = (int)v;
        else if (strcmp(key,"IGNITION_POWER")==0)  ignition_power = v;
        else if (strcmp(key,"IGNITION_STEPS")==0)  ignition_steps = v;
        else if (strcmp(key,"GAUSS_XC")==0)        gauss_xc = v;
        else if (strcmp(key,"GAUSS_RC")==0)        gauss_rc = v;
        else if (strcmp(key,"GAUSS_SX")==0)        gauss_sx = v;
        else if (strcmp(key,"GAUSS_SR")==0)        gauss_sr = v;
        else if (strcmp(key,"PATCH_STEPS")==0)     patch_steps = v;
        else if (strcmp(key,"PATCH_TEMP")==0)      patch_temp = v;
        else if (strcmp(key,"P_TARGET")==0)        p_target = v;
    }
    fclose(fp);
    if (max_rate < 0.0) max_rate = 0.0;
    if (max_rate > 0.5) max_rate = 0.5;
    if (ramp_cold > max_rate) ramp_cold = max_rate;
    if (max_down_rate < max_rate) max_down_rate = max_rate;
    if (max_down_rate > 0.9) max_down_rate = 0.9;
#endif
}

/* ============================================================
   ADJUST：每迭代更新物性/UDM、积分功率、执行 D3 控制
   ============================================================ */
DEFINE_ADJUST(my_adjust, d)
{
#if !RP_HOST
    real I_field_beg;
    Thread *t; cell_t c;
    real tp_local = 0.0, sw_local = 0.0, aw_local = 0.0;

    if (!state_loaded)
    {
        FILE *fp = fopen("control_state.txt", "r");
        state_loaded = 1;
        if (fp)
        {
            real v = 0.0, tv = 0.0, pv = 0.0;
            int n = fscanf(fp, "%lf %lf %lf", &v, &tv, &pv);
            if (n >= 1 && v > 0.0) coil_current = v;
            if (n >= 2 && tv > 0.0) tmax_plasma = tv;
            if (n >= 3) p_prev = pv;
            fclose(fp);
        }
    }
    I_field_beg = coil_current;
    load_control_config();

    /* 全场物性、UDM 中间量 */
    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            real xc[ND_ND], temp, r;
            C_CENTROID(xc, c, t);
            temp = C_T(c, t);
            r = xc[1]; if (r < 1e-10) r = 1e-10;

            /* 点火种子 patch：前 N 步把线圈区附近强制设为高温，跨过 sigma 阈值 */
            if (ignition_assist && iter_index < patch_steps)
            {
                real dx = xc[0] - gauss_xc, dr = r - gauss_rc;
                if (dx*dx/(gauss_sx*gauss_sx) + dr*dr/(gauss_sr*gauss_sr) < 4.0)
                    C_T(c,t) = patch_temp;
                temp = C_T(c,t);
            }

            C_UDMI(c,t,0) = (temp < SIGMA_SWITCH_T) ? SIGMA_LOW_TEMP
                            : air_electrical_conductivity_0_1atm(temp);
            C_UDMI(c,t,1) = safe_udsg(c,t,0,0);
            C_UDMI(c,t,2) = safe_udsg(c,t,0,1);
            C_UDMI(c,t,3) = safe_udsg(c,t,1,0);
            C_UDMI(c,t,4) = safe_udsg(c,t,1,1);
            C_UDMI(c,t,6) = C_UDSI(c,t,0)*C_UDSI(c,t,0)
                          + C_UDSI(c,t,1)*C_UDSI(c,t,1);
            {
                real q_raw = 0.5*OMIGA*OMIGA*C_UDMI(c,t,0)*C_UDMI(c,t,6);
                real q_old = C_UDMI(c,t,20);
                real q_use = q_raw;
                C_UDMI(c,t,7) = q_raw;           /* 精确焦耳热（积分/控制口径） */
                if (q_old > 0.0 && q_raw > q_old*Q_GROWTH)
                    q_use = q_old*Q_GROWTH;       /* 防 sigma 正反馈单步爆燃 */
                if (ignition_assist && iter_index < ignition_steps)
                {
                    real fade = 1.0 - iter_index/ignition_steps;
                    real dx = xc[0] - gauss_xc, dr = r - gauss_rc;
                    real g = exp(-(dx*dx)/(2.0*gauss_sx*gauss_sx)
                               -(dr*dr)/(2.0*gauss_sr*gauss_sr));
                    /* 2D 轴对称楔体积 -> 归一化到总功率 */
                    q_use += ignition_power*fade*g/(TWO_PI*3.14159265e-4);
                }
                C_UDMI(c,t,20) = q_use;          /* 能量方程实际热源 */
            }
            C_UDMI(c,t,8) = -0.5*OMIGA*C_UDMI(c,t,0)*
                (C_UDSI(c,t,0)*safe_udsg(c,t,1,1)
               - C_UDSI(c,t,1)*safe_udsg(c,t,0,1));
            C_UDMI(c,t,9) = -0.5*OMIGA*C_UDMI(c,t,0)*
                (C_UDSI(c,t,0)*safe_udsg(c,t,1,0)
               - C_UDSI(c,t,1)*safe_udsg(c,t,0,0));
            C_UDMI(c,t,10) = C_UDSI(c,t,0)/(r*r);
            C_UDMI(c,t,11) = C_UDSI(c,t,1)/(r*r);
            C_UDMI(c,t,12) = OMIGA*C_UDSI(c,t,1);
            C_UDMI(c,t,13) = -OMIGA*C_UDSI(c,t,0);
            C_UDMI(c,t,14) = C_UDMI(c,t,0)*C_UDMI(c,t,12);
            C_UDMI(c,t,15) = C_UDMI(c,t,0)*C_UDMI(c,t,13);
            C_UDMI(c,t,16) = C_UDSI(c,t,0)/r + safe_udsg(c,t,0,1);
            C_UDMI(c,t,17) = C_UDSI(c,t,1)/r + safe_udsg(c,t,1,1);
            C_UDMI(c,t,18) = -safe_udsg(c,t,0,0);
            C_UDMI(c,t,19) = -safe_udsg(c,t,1,0);
            C_UDMI(c,t,5) = coil_current;
        }
        end_c_loop(c, t)
    }

    /* plasma 区积分：C_VOLUME 为 1 弧度楔体积，须乘 2pi */
    {
        Thread *tm; cell_t cm;
        real p_local = 0.0;
        thread_loop_c(tm, d)
        {
            real tg = 0.0;
            begin_c_loop(cm, tm)
                if (C_T(cm,tm) > tg) tg = C_T(cm,tm);
            end_c_loop(cm, tm)
            if (tg > tmax_plasma) tmax_plasma = tg;

            if (THREAD_ID(tm) == PLASMA_ZONE_ID)
            {
                begin_c_loop(cm, tm)
                {
                    real cv = C_VOLUME(cm,tm);
                    real a2 = C_UDMI(cm,tm,6);
                    p_local  += C_UDMI(cm,tm,7)*cv;
                    sw_local += C_UDMI(cm,tm,0)*a2*cv;
                    aw_local += a2*cv;
                }
                end_c_loop(cm, tm)
            }
        }
        plasma_power = TWO_PI*PRF_GRSUM1(p_local);
        {
            real sw = PRF_GRSUM1(sw_local), aw = PRF_GRSUM1(aw_local);
            sigma_eff = (aw > 1.0e-30) ? sw/aw : SIGMA_LOW_TEMP;
        }
    }

    /* D3 自适应 beta 控制律（稳态适配） */
    iter_index++;
    {
        real Pc = plasma_power, Pt = p_target, dincr, I_old = coil_current;
        if (Pc < p_floor) Pc = p_floor;
        if (Pc < p_ignite)
        {
            beta = beta_cold;
            dincr = ramp_cold*I_old;
        }
        else
        {
            if      (Pc <  Pt && Pc <  p_prev) beta = beta_low;
            else if (Pc >= Pt && Pc >= p_prev) beta = beta_high;
            else beta = (Pc < Pt) ? beta_low : 0.0;
            if (beta_mode == 1)
                beta = 1.0/(sqrt(Pt/Pc) + 1.0);
            dincr = beta*(Pt/Pc - 1.0)*I_old;
            if (dincr >  max_rate*I_old)       dincr =  max_rate*I_old;
            if (dincr < -max_down_rate*I_old)  dincr = -max_down_rate*I_old;
        }
        coil_current = I_old + dincr;
        if (coil_current > i_max_a) coil_current = i_max_a;
        if (coil_current < i_min_a) coil_current = i_min_a;
        p_prev = Pc;
        tmax_prev = tmax_plasma;
    }

    /* 场线性缩放：A(I_new)=A(I_old)*I_new/I_old，消除显式源项滞后 */
    if (field_follow && I_field_beg > 1.0e-9)
    {
        real scl = coil_current/I_field_beg;
        Thread *ts; cell_t cs;
        if (scl < scale_min) scl = scale_min;
        if (scl > scale_max) scl = scale_max;
        field_scale_last = scl;
        if (fabs(scl-1.0) > 1.0e-8)
        {
            thread_loop_c(ts, d)
            {
                begin_c_loop(cs, ts)
                {
                    C_UDSI(cs,ts,0) *= scl;
                    C_UDSI(cs,ts,1) *= scl;
                }
                end_c_loop(cs, ts)
            }
        }
    }

    /* 状态与日志 */
    {
        FILE *fp = fopen("control_state.txt","w");
        if (fp) { fprintf(fp,"%.6f %.6f %.6f\n",coil_current,tmax_plasma,plasma_power); fclose(fp); }
    }
    {
        static int nlog = 0;
        FILE *fp = fopen("control_log.csv", (nlog++ == 0) ? "w" : "a");
        if (fp)
        {
            if (nlog == 1)
                fprintf(fp,"iter,I_A,P_plasma_W,err_pct,Tmax_K,sigma_eff,beta,field_scale,max_rate_param\n");
            fprintf(fp,"%d,%.6f,%.6f,%.6f,%.4f,%.6f,%.8f,%.6f,%.3f\n",
                iter_index+iter_offset, coil_current, plasma_power,
                100.0*(p_target-plasma_power)/p_target,
                tmax_plasma, sigma_eff, beta, field_scale_last, max_rate, (ignition_assist && iter_index<ignition_steps)?1:0);
            fclose(fp);
        }
    }
    Message("[ICP_CTRL] it=%d I=%.3fA P=%.4fW err=%.2f%% T=%.1fK sig=%.3f\n",
            iter_index+iter_offset, coil_current, plasma_power,
            100.0*(p_target-plasma_power)/p_target,
            tmax_plasma, sigma_eff);
#endif
}

/* ============================================================
   源项：线圈 / 等离子体 / 空气 的 UDS，洛伦兹力，焦耳热
   ============================================================ */
DEFINE_SOURCE(source_uds0_coil, c, t, dS, eqn)
{
    real Jc = coil_current/(3.1415926*0.004*0.004);
    dS[eqn] = 0.0;
    return 1.2567e-6*Jc - C_UDMI(c,t,10);
}
DEFINE_SOURCE(source_uds1_coil, c, t, dS, eqn)
{
    dS[eqn] = 0.0;
    return -C_UDMI(c,t,11);
}
DEFINE_SOURCE(source_uds0_plasma, c, t, dS, eqn)
{
    real xc[ND_ND], r, u, v;
    C_CENTROID(xc,c,t); r = xc[1]; if (r < 1e-10) r = 1e-10;
    u = C_U(c,t); v = C_V(c,t);
    dS[eqn] = 0.0;
    return 1.2567e-6*C_UDMI(c,t,0)*OMIGA*C_UDSI(c,t,1)
         - C_UDMI(c,t,10)
         - 1.2567e-6*C_UDMI(c,t,0)*(u*C_UDMI(c,t,1)+v*C_UDMI(c,t,2)
                                     + v*C_UDSI(c,t,0)/r);
}
DEFINE_SOURCE(source_uds1_plasma, c, t, dS, eqn)
{
    real xc[ND_ND], r, u, v;
    C_CENTROID(xc,c,t); r = xc[1]; if (r < 1e-10) r = 1e-10;
    u = C_U(c,t); v = C_V(c,t);
    dS[eqn] = 0.0;
    return -1.2567e-6*C_UDMI(c,t,0)*OMIGA*C_UDSI(c,t,0)
         - C_UDMI(c,t,11)
         - 1.2567e-6*C_UDMI(c,t,0)*(u*C_UDMI(c,t,3)+v*C_UDMI(c,t,4)
                                     + v*C_UDSI(c,t,1)/r);
}
DEFINE_SOURCE(source_uds0_air, c, t, dS, eqn)
{
    dS[eqn] = 0.0; return -C_UDMI(c,t,10);
}
DEFINE_SOURCE(source_uds1_air, c, t, dS, eqn)
{
    dS[eqn] = 0.0; return -C_UDMI(c,t,11);
}
DEFINE_SOURCE(z_potential_Vector, c, t, dS, eqn)
{
    dS[eqn] = 0.0; return C_UDMI(c,t,9);
}
DEFINE_SOURCE(r_potential_Vector, c, t, dS, eqn)
{
    dS[eqn] = 0.0; return C_UDMI(c,t,8);
}
DEFINE_SOURCE(energy_Joule, c, t, dS, eqn)
{
    dS[eqn] = 0.0; return C_UDMI(c,t,20);
}
