#include "udf.h"
#include <math.h>
#include <stdio.h>

/* 外部函数：0.1atm空气电导率查表 */
extern real air_electrical_conductivity_0_1atm(real temp);

/* ====================== 全局控制参数 ====================== */
#define P_TARGET          30000.0   /* 目标焦耳沉积功率：30 kW */
#define MAX_CURRENT_STEP  0.02      /* 单步电流最大变化率：±2% */
#define I_MAX             2000.0    /* 线圈电流硬上限：2000 A */
#define T_PROTECT         1000.0    /* 超温保护阈值：最高温超过此值电流只降不升 */
static real I_coil = 350.0;        /* 线圈电流初始值，冷态启动用350A */

/* 运行时可调参数：从工作目录下的 icp_control.cfg 读取（4 个数：目标功率 / 单步变化率 / 电流上限 / 超温阈值）
   文件不存在或格式不对时，自动回退到上面的编译期默认值。 */
#define ICP_CFG_FILE "icp_control.cfg"
static void icp_load_cfg(real *p_t, real *step, real *imax, real *tprot)
{
    FILE *fp = fopen(ICP_CFG_FILE, "r");
    double a, b, c, d;
    if (fp)
    {
        if (fscanf(fp, "%lf %lf %lf %lf", &a, &b, &c, &d) == 4)
        {
            *p_t   = (real)a;
            *step  = (real)b;
            *imax  = (real)c;
            *tprot = (real)d;
        }
        fclose(fp);
    }
}
/* ========================================================== */

/* Centerline seed-conductivity scheme:
   sigma is patched to 1 S/m inside the axial ignition zone
   (r < 0.0375 m) while the gas is still cold (T < 4550 K).
   As soon as T crosses 4550 K the lookup table takes over
   and the real plasma conductivity drives the physics. */

DEFINE_ADJUST(my_adjust, d)
{
    real PI = 3.14159;
    real OMIGA = 10.68e6;
    Thread* t;
    cell_t c;
    real P_total;
    real max_temp;
    real I_target;
    real I_max_step;
    real I_min_step;
    real P_target = P_TARGET;
    real step_rate = MAX_CURRENT_STEP;
    real I_hard_max = I_MAX;
    real T_prot = T_PROTECT;

    /* 每步从配置文件重载控制参数，支持热失控时不停机收紧 */
    icp_load_cfg(&P_target, &step_rate, &I_hard_max, &T_prot);

    P_total = 0.0;
    max_temp = 0.0;

    /* 遍历所有单元格，计算物理量并统计全局参数 */
    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            real xc[ND_ND];
            real temp;
            real r;

            C_CENTROID(xc, c, t);
            temp = C_T(c, t);
            r = xc[1];
            if (r < 1e-10) r = 1e-10;

            /* ---------- 电导率分区策略 ---------- */
            if (r < 0.0375)
            {
                if (temp < 4550.0)
                    C_UDMI(c, t, 0) = 1.0;
                else
                    C_UDMI(c, t, 0) = air_electrical_conductivity_0_1atm(temp);
            }
            else
            {
                C_UDMI(c, t, 0) = air_electrical_conductivity_0_1atm(temp);
            }

            /* ---------- 电磁场衍生量计算 ---------- */
            C_UDMI(c, t, 1) = C_UDSI_G(c, t, 0)[0]; /* ax */
            C_UDMI(c, t, 2) = C_UDSI_G(c, t, 0)[1]; /* ay */
            C_UDMI(c, t, 3) = C_UDSI_G(c, t, 1)[0]; /* bx */
            C_UDMI(c, t, 4) = C_UDSI_G(c, t, 1)[1]; /* by */

            C_UDMI(c, t, 6) = C_UDMI(c, t, 0) * C_UDMI(c, t, 0) + C_UDMI(c, t, 1) * C_UDMI(c, t, 1); /* |A|^2 */
            C_UDMI(c, t, 7) = 0.5 * C_UDMI(c, t, 0) * OMIGA * OMIGA * C_UDMI(c, t, 6); /* 焦耳热功率密度 */

            C_UDMI(c, t, 8) = -0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[1] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[1]); /* Fr */
            C_UDMI(c, t, 9) = -0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[0] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[0]); /* Fz */

            C_UDMI(c, t, 10) = C_UDMI(c, t, 0) / (r * r); /* a/r^2 */
            C_UDMI(c, t, 11) = C_UDMI(c, t, 1) / (r * r); /* b/r^2 */

            C_UDMI(c, t, 12) = OMIGA * C_UDMI(c, t, 1);  /* Er */
            C_UDMI(c, t, 13) = -OMIGA * C_UDMI(c, t, 0); /* Ei */

            C_UDMI(c, t, 14) = C_UDMI(c, t, 0) * C_UDMI(c, t, 12); /* Jr */
            C_UDMI(c, t, 15) = C_UDMI(c, t, 0) * C_UDMI(c, t, 13); /* Ji */

            /* Bz */
            C_UDMI(c, t, 16) = C_UDMI(c, t, 0) / r + C_UDSI_G(c, t, 0)[1];
            C_UDMI(c, t, 17) = C_UDMI(c, t, 1) / r + C_UDSI_G(c, t, 1)[1];
            /* Br */
            C_UDMI(c, t, 18) = -C_UDSI_G(c, t, 0)[0];
            C_UDMI(c, t, 19) = -C_UDSI_G(c, t, 1)[0];

            /* 全局统计量累加 */
            P_total += C_UDMI(c, t, 7) * C_VOLUME(c, t);
            if (temp > max_temp) max_temp = temp;
        }
        end_c_loop(c, t)
    }

    /* 并行全局归约：仅并行模式下执行，串行模式下累加值即为全局值 */
#ifdef PARALLEL
    P_total = PRF_GRSUM1(P_total);
    max_temp = PRF_GRMAX1(max_temp);
#endif

    /* ====================== 功率闭环控制 ====================== */
    if (P_total > 1e-6)
    {
        I_target = I_coil * sqrt(P_target / P_total);
        I_max_step = I_coil * (1.0 + step_rate);
        I_min_step = I_coil * (1.0 - step_rate);

        /* 1. 单步变化率限幅：±step_rate */
        if (I_target > I_max_step)
            I_target = I_max_step;
        else if (I_target < I_min_step)
            I_target = I_min_step;

        /* 2. 超温保护：最高温度>T_prot时，强制电流只降不升 */
        if (max_temp > T_prot && I_target > I_coil)
        {
            I_target = I_coil;
        }

        /* 3. 电流硬上限钳位 */
        if (I_target > I_hard_max)
            I_target = I_hard_max;

        /* 下限兜底 */
        if (I_target < 0.0)
            I_target = 0.0;

        I_coil = I_target;
    }

    /* 控制台监控输出：仅主机节点打印，避免多节点刷屏 */
#ifndef RP_NODE
    printf("[Power Control] T_max: %.1f K | P_Joule: %.2f W | I_Coil: %.2f A\n",
        max_temp, P_total, I_coil);
#endif
}

/***********************************************/
/* UDS0 线圈区源项：电流使用全局闭环控制变量 */
DEFINE_SOURCE(source_uds0_coil, c, t, dS, eqn)
{
    real source;
    real PI = 3.1415926;
    real miu = 1.2567e-6;
    real R = 0.004; /* 线圈半径 m */
    real Ic = I_coil; /* 线圈电流：全局控制变量 */
    real Jc = Ic / (PI * R * R);
    real xc[ND_ND];
    C_CENTROID(xc, c, t);
    source = miu * Jc - C_UDMI(c, t, 10);
    dS[eqn] = 0.0;
    return source;
}

/***********************************************/
DEFINE_SOURCE(source_uds1_coil, c, t, dS, eqn)
{
    real source;
    source = -C_UDMI(c, t, 11);
    dS[eqn] = 0.0;
    return source;
}

/***********************************************/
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
    if (r < 1e-10) r = 1e-10;
    source = miu * C_UDMI(c, t, 0) * OMIGA * C_UDMI(c, t, 1) - C_UDMI(c, t, 10) - miu * C_UDMI(c, t, 0) * (u * C_UDMI(c, t, 1) + v * C_UDSI_G(c, t, 0)[1] + v * C_UDMI(c, t, 0) / r);
    dS[eqn] = 0.0;
    return source;
}

/***********************************************/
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
    if (r < 1e-10) r = 1e-10;
    source = -miu * C_UDMI(c, t, 0) * OMIGA * C_UDMI(c, t, 0) - C_UDMI(c, t, 11) - miu * C_UDMI(c, t, 0) * (u * C_UDSI_G(c, t, 1)[0] + v * C_UDSI_G(c, t, 1)[1] + v * C_UDMI(c, t, 1) / r);
    dS[eqn] = 0.0;
    return source;
}

/***********************************************/
DEFINE_SOURCE(source_uds0_air, c, t, dS, eqn)
{
    real source;
    source = -C_UDMI(c, t, 10);
    dS[eqn] = 0.0;
    return source;
}

/***********************************************/
DEFINE_SOURCE(source_uds1_air, c, t, dS, eqn)
{
    real source;
    source = -C_UDMI(c, t, 11);
    dS[eqn] = 0.0;
    return source;
}

/***********************************************/
DEFINE_SOURCE(z_potential_Vector, c, t, dS, eqn)
{
    real source;
    source = C_UDMI(c, t, 9);
    dS[eqn] = 0.0;
    return source;
}

/************************************************/
DEFINE_SOURCE(r_potential_Vector, c, t, dS, eqn)
{
    real source;
    source = C_UDMI(c, t, 8);
    dS[eqn] = 0.0;
    return source;
}

/************************************************/
DEFINE_SOURCE(energy_Joule, c, t, dS, eqn)
{
    real source;
    source = C_UDMI(c, t, 7);
    dS[eqn] = 0.0;
    return source;
}
