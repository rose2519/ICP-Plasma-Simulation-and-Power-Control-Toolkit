#include "udf.h"
#include <math.h>
#include <stdio.h>

/* 外部函数：0.1atm空气电导率查表 */
extern real air_electrical_conductivity_0_1atm(real temp);

/* ====================== 全局控制参数 ====================== */
/* 功率闭环控制参数 */
#define P_TARGET          30000.0   /* 目标感应焦耳沉积功率：30 kW */
#define MAX_CURRENT_STEP  0.05      /* 单步电流最大变化率：±5% */

/* 高斯热源启动参数 */
#define GAUSS_POWER       30000.0   /* 高斯热源总功率：30 kW */
#define GAUSS_R0          0.025     /* 高斯热源径向特征半径：m */
#define GAUSS_DECAY_STEP  0.05      /* 每步热源衰减比例：5% */
#define SWITCH_TEMP       5500.0    /* 开始撤除热源的最高温度阈值：K */
#define SWITCH_POWER      25000.0   /* 开始撤除热源的感应功率阈值：W */

/* 全局静态变量（迭代步间保持） */
static real I_coil = 350.0;        /* 线圈电流，初始350A用于冷态启动 */
static real gauss_decay = 1.0;     /* 高斯热源衰减系数：1.0=全开，0=全关 */
/* ========================================================== */

/* Centerline seed-conductivity scheme (modified 2026-10-13):
   sigma is patched to 1 S/m inside the axial ignition zone
   (r < 0.0375 m) while the gas is still cold (T < 4550 K).
   As soon as T crosses 4550 K the lookup table takes over
   and the real plasma conductivity drives the physics.
   Auxiliary Gaussian heat source is added for fast startup,
   smoothly removed after plasma self-sustaining. */

DEFINE_ADJUST(my_adjust, d)
{
    real PI = 3.14159;
    real OMIGA = 10.68e6;
    Thread* t;
    cell_t c;

    /* 全局统计量 */
    real P_joule = 0.0;    /* 总感应焦耳功率 */
    real sum_w = 0.0;      /* 高斯权重体积分，用于功率归一化 */
    real max_temp = 0.0;   /* 全场最高温度 */
    real q0;               /* 高斯热源峰值功率密度 */

    /* ====================== 第一次遍历：计算所有物理量+高斯权重+全局统计 ====================== */
    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            real xc[ND_ND];
            C_CENTROID(xc, c, t);
            real temp = C_T(c, t);
            real r = xc[1];
            if (r < 1e-10) r = 1e-10;

            /* ---------- 电导率分区策略（完全保留原设定） ---------- */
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

            /* ---------- 电磁场衍生量计算（原有逻辑不变） ---------- */
            C_UDMI(c, t, 1) = C_UDSI_G(c, t, 0)[0]; //ax
            C_UDMI(c, t, 2) = C_UDSI_G(c, t, 0)[1]; //ay
            C_UDMI(c, t, 3) = C_UDSI_G(c, t, 1)[0]; //bx
            C_UDMI(c, t, 4) = C_UDSI_G(c, t, 1)[1]; //by

            C_UDMI(c, t, 6) = C_UDSI(c, t, 0) * C_UDSI(c, t, 0) + C_UDSI(c, t, 1) * C_UDSI(c, t, 1); //|A|²
            C_UDMI(c, t, 7) = 0.5 * C_UDMI(c, t, 0) * OMIGA * OMIGA * C_UDMI(c, t, 6); //焦耳热功率密度

            C_UDMI(c, t, 8) = -0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[1] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[1]); //Fr
            C_UDMI(c, t, 9) = -0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[0] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[0]); //Fz

            C_UDMI(c, t, 10) = C_UDSI(c, t, 0) / (r * r); // a/r²
            C_UDMI(c, t, 11) = C_UDSI(c, t, 1) / (r * r); // b/r²

            C_UDMI(c, t, 12) = OMIGA * C_UDSI(c, t, 1);  // Er
            C_UDMI(c, t, 13) = -OMIGA * C_UDSI(c, t, 0); // Ei

            C_UDMI(c, t, 14) = C_UDMI(c, t, 0) * C_UDMI(c, t, 12); // Jr 
            C_UDMI(c, t, 15) = C_UDMI(c, t, 0) * C_UDMI(c, t, 13); // Ji

            // Bz
            C_UDMI(c, t, 16) = C_UDSI(c, t, 0) / r + C_UDSI_G(c, t, 0)[1];
            C_UDMI(c, t, 17) = C_UDSI(c, t, 1) / r + C_UDSI_G(c, t, 1)[1];
            // Br
            C_UDMI(c, t, 18) = -C_UDSI_G(c, t, 0)[0];
            C_UDMI(c, t, 19) = -C_UDSI_G(c, t, 1)[0];

            /* ---------- 新增：计算高斯权重，存入UDMI[5]，同时统计全局量 ---------- */
            real w = exp(-r * r / (2.0 * GAUSS_R0 * GAUSS_R0));
            C_UDMI(c, t, 5) = w; // 临时存权重，第二次遍历缩放为功率密度

            sum_w += w * C_VOLUME(c, t);
            P_joule += C_UDMI(c, t, 7) * C_VOLUME(c, t);
            if (temp > max_temp) max_temp = temp;
        }
        end_c_loop(c, t)
    }

    /* 并行全局归约：多节点计算时汇总全局统计量（串行下自动失效） */
    sum_w = PRF_GRSUM1(sum_w);
    P_joule = PRF_GRSUM1(P_joule);
    max_temp = PRF_GRMAX1(max_temp);

    /* ====================== 高斯热源衰减控制 ====================== */
    /* 双判据满足则逐步撤除热源：最高温达标 且 感应功率达标 */
    if (max_temp >= SWITCH_TEMP && P_joule >= SWITCH_POWER)
    {
        gauss_decay -= GAUSS_DECAY_STEP;
        if (gauss_decay < 0.0) gauss_decay = 0.0;
    }

    /* 计算高斯热源峰值功率密度，归一化保证总功率精准 */
    if (sum_w > 1e-20)
        q0 = (GAUSS_POWER * gauss_decay) / sum_w;
    else
        q0 = 0.0;

    /* ====================== 第二次遍历：将高斯权重缩放为实际功率密度 ====================== */
    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            C_UDMI(c, t, 5) *= q0;
        }
        end_c_loop(c, t)
    }

    /* ====================== 30kW恒功率闭环控制（热源完全撤除后启动） ====================== */
    if (gauss_decay <= 0.0 && P_joule > 1e-6)
    {
        real I_target = I_coil * sqrt(P_TARGET / P_joule);
        real I_max = I_coil * (1.0 + MAX_CURRENT_STEP);
        real I_min = I_coil * (1.0 - MAX_CURRENT_STEP);

        /* 单步变化率限幅 */
        if (I_target > I_max)
            I_coil = I_max;
        else if (I_target < I_min)
            I_coil = I_min;
        else
            I_coil = I_target;
    }

    /* ====================== 控制台监控输出（仅主机节点打印） ====================== */
#if RP_HOST
    printf("[Startup Control] T_max: %.1f K | P_Joule: %.2f W | P_Gauss: %.2f W | Decay: %.2f | I_Coil: %.2f A\n",
        max_temp, P_joule, GAUSS_POWER * gauss_decay, gauss_decay, I_coil);
#endif
}

/***********************************************/
/* UDS0 线圈区源项：电流使用全局闭环控制变量 */
DEFINE_SOURCE(source_uds0_coil, c, t, dS, eqn)
{
    real source;
    real PI = 3.1415926;
    real miu = 1.2567e-6;
    real R = 0.004; // 线圈半径 m
    real Ic = I_coil; // 线圈电流：全局控制变量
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
    C_CENTROID(xc, c, t);
    real r = xc[1];
    real u = C_U(c, t);
    real v = C_V(c, t);
    if (r < 1e-10) r = 1e-10;
    source = miu * C_UDMI(c, t, 0) * OMIGA * C_UDSI(c, t, 1) - C_UDMI(c, t, 10) - miu * C_UDMI(c, t, 0) * (u * C_UDMI(c, t, 1) + v * C_UDMI(c, t, 2) + v * C_UDSI(c, t, 0) / r);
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
    C_CENTROID(xc, c, t);
    real r = xc[1];
    real u = C_U(c, t);
    real v = C_V(c, t);
    if (r < 1e-10) r = 1e-10;
    source = -miu * C_UDMI(c, t, 0) * OMIGA * C_UDSI(c, t, 0) - C_UDMI(c, t, 11) - miu * C_UDMI(c, t, 0) * (u * C_UDMI(c, t, 3) + v * C_UDMI(c, t, 4) + v * C_UDSI(c, t, 1) / r);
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
    /* 感应焦耳热 + 高斯辅助热源 叠加 */
    source = C_UDMI(c, t, 7) + C_UDMI(c, t, 5);
    dS[eqn] = 0.0;
    return source;
}
