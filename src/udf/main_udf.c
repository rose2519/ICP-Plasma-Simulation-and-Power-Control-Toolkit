#include "udf.h"
#include <math.h>
#include <stdio.h>

/* 外部函数：0.1atm空气电导率查表 */
extern real air_electrical_conductivity_0_1atm(real temp);

/* ====================== 功率控制参数 ====================== */
#define P_TARGET          30000.0   /* 目标焦耳沉积功率：30 kW */
#define MAX_CURRENT_STEP  0.05      /* 单步电流最大变化率：±5% */
static real I_coil = 350.0;        /* 线圈电流初始值，冷态启动用350A */
/* ========================================================== */

/* Centerline seed-conductivity scheme (modified 2026-10-13):
   sigma is patched to 1 S/m inside the axial ignition zone
   (r < 0.0375 m) while the gas is still cold (T < 4550 K).
   As soon as T crosses 4550 K the lookup table takes over
   and the real plasma conductivity drives the physics. */

DEFINE_ADJUST(my_adjust, d)
{
    real PI = 3.14159;
    real f = 1.7e6;
    real OMIGA = 10.68e6;
    Thread* t;
    cell_t c;
    real P_total = 0.0;  /* 全局总焦耳沉积功率，用于闭环控制 */

    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            real xc[ND_ND];
            C_CENTROID(xc, c, t);
            real temp = C_T(c, t);
            real x = xc[0];
            real r = xc[1];
            if (r < 1e-10) r = 1e-10;

            /* ---------- 修改1：电导率分区策略 ---------- */
            // 中心点火区 r<0.0375m：T<4550K 给种子电导率1 S/m，≥4550K 切换查表
            // 外围区 r≥0.0375m：全程使用真实电导率查表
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
            /* ------------------------------------------ */

            C_UDMI(c, t, 1) = C_UDSI_G(c, t, 0)[0]; //ax
            C_UDMI(c, t, 2) = C_UDSI_G(c, t, 0)[1]; //ay
            C_UDMI(c, t, 3) = C_UDSI_G(c, t, 1)[0]; //bx
            C_UDMI(c, t, 4) = C_UDSI_G(c, t, 1)[1]; //by

            C_UDMI(c, t, 6) = C_UDSI(c, t, 0) * C_UDSI(c, t, 0) + C_UDSI(c, t, 1) * C_UDSI(c, t, 1);//a+b
            C_UDMI(c, t, 7) = 0.5 * C_UDMI(c, t, 0) * OMIGA * OMIGA * C_UDMI(c, t, 6);//焦耳热功率密度

            C_UDMI(c, t, 8) = -0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[1] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[1]);//Fr
            C_UDMI(c, t, 9) = -0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[0] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[0]);//Fz

            C_UDMI(c, t, 10) = C_UDSI(c, t, 0) / (r * r);//   a/r2
            C_UDMI(c, t, 11) = C_UDSI(c, t, 1) / (r * r);//   b/r2

            C_UDMI(c, t, 12) = OMIGA * C_UDSI(c, t, 1);  // Er
            C_UDMI(c, t, 13) = -OMIGA * C_UDSI(c, t, 0); // Ei

            C_UDMI(c, t, 14) = C_UDMI(c, t, 0) * C_UDMI(c, t, 12);// Jr 
            C_UDMI(c, t, 15) = C_UDMI(c, t, 0) * C_UDMI(c, t, 13);// Ji

            //Bz
            C_UDMI(c, t, 16) = C_UDSI(c, t, 0) / r + C_UDSI_G(c, t, 0)[1];
            C_UDMI(c, t, 17) = C_UDSI(c, t, 1) / r + C_UDSI_G(c, t, 1)[1];
            //Br
            C_UDMI(c, t, 18) = -C_UDSI_G(c, t, 0)[0];
            C_UDMI(c, t, 19) = -C_UDSI_G(c, t, 1)[0];

            /* 累加体积分：计算全局总焦耳功率 */
            P_total += C_UDMI(c, t, 7) * C_VOLUME(c, t);
        }
        end_c_loop(c, t)
    }

    /* ====================== 修改2：恒功率闭环控制 ====================== */
    // 物理依据：感应焦耳功率 ∝ 线圈电流平方，因此目标电流 = 当前电流 * sqrt(目标功率/实际功率)
    // 限制：单步电流变化不超过 ±5%，避免场剧烈震荡导致发散
    if (P_total > 1e-6)  // 初始迭代功率为0时跳过，避免除零
    {
        real I_target = I_coil * sqrt(P_TARGET / P_total);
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

    /* 控制台打印监控信息，方便查看收敛过程 */
    printf("[Power Control] Actual Joule Power: %.2f W | Coil Current: %.2f A\n", P_total, I_coil);
}

/***********************************************/
// UDS0 线圈区源项：电流改为全局闭环控制变量
DEFINE_SOURCE(source_uds0_coil, c, t, dS, eqn)
{
    real source;
    real PI = 3.1415926;
    real OMIGA = 10.68e6;
    real miu = 1.2567e-6;
    real R = 0.004; // 线圈半径 m
    real Ic = I_coil; // 线圈电流：使用闭环控制的全局变量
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
    real T = C_T(c, t);
    real xc[ND_ND];
    C_CENTROID(xc, c, t);
    source = C_UDMI(c, t, 7);
    dS[eqn] = 0.0;
    return source;
}
