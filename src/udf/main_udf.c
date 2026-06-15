#include "udf.h"
#include <math.h>
#include <stdio.h>

/* ========= 文献2019 常量定义 ========= */
#define PI          3.1415926
#define FREQ        1.78e6
#define OMIGA       (2.0 * PI * FREQ)
#define MIU0        1.2567e-6
#define COIL_R      0.004
#define COIL_CURR   412.0
#define TORCH_R     0.0351
/* ==================================== */

DEFINE_ADJUST(my_adjust, d)
{
    Thread* t;
    cell_t c;
    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            real xc[ND_ND];
            C_CENTROID(xc, c, t);
            real temp = C_T(c, t);
            real r = xc[1];
            real r_safe = (r < 1e-10) ? 1e-10 : r;

            /* 1. 电导率 UDM0 */
            if (r < TORCH_R)
            {
                if (temp <= 5000.0)
                {
                    C_UDMI(c, t, 0) = 125.0;
                }
                else if (temp <= 10500.0)
                {
                    real a = 5.368e-13;
                    real b = 3.935;
                    C_UDMI(c, t, 0) = a * pow(temp, b);
                }
                else
                {
                    C_UDMI(c, t, 0) = 3286.0;
                }
            }
            else
            {
                C_UDMI(c, t, 0) = 0.1;
            }

            /* 2. UDS 梯度 UDM1~4 【修复：必须加数组下标】 */
            C_UDMI(c, t, 1) = C_UDSI_G(c, t, 0)[0];  // UDS0 x梯度
            C_UDMI(c, t, 2) = C_UDSI_G(c, t, 0)[1];  // UDS0 r梯度
            C_UDMI(c, t, 3) = C_UDSI_G(c, t, 1)[0];  // UDS1 x梯度
            C_UDMI(c, t, 4) = C_UDSI_G(c, t, 1)[1];  // UDS1 r梯度

            /* 3. 磁矢势模平方 UDM6 */
            C_UDMI(c, t, 6) = C_UDSI(c, t, 0) * C_UDSI(c, t, 0)
                + C_UDSI(c, t, 1) * C_UDSI(c, t, 1);

            /* 4. 焦耳热 UDM7 【修复：补全赋值】 */
            C_UDMI(c, t, 7) = 0.5 * C_UDMI(c, t, 0) * OMIGA * OMIGA * C_UDMI(c, t, 6);

            /* 5. 洛伦兹力 UDM8(径向) UDM9(轴向) */
            C_UDMI(c, t, 8) = -0.5 * OMIGA * C_UDMI(c, t, 0)
                * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[1]
                    - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[1]);

            C_UDMI(c, t, 9) = -0.5 * OMIGA * C_UDMI(c, t, 0)
                * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[0]
                    - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[0]);

            /* 6. 辅助项 UDM10~11 */
            C_UDMI(c, t, 10) = C_UDSI(c, t, 0) / (r_safe * r_safe);
            C_UDMI(c, t, 11) = C_UDSI(c, t, 1) / (r_safe * r_safe);

            /* 7. 电场 UDM12~13 */
            C_UDMI(c, t, 12) = OMIGA * C_UDSI(c, t, 1);
            C_UDMI(c, t, 13) = -OMIGA * C_UDSI(c, t, 0);

            /* 8. 电流密度 UDM14~15 */
            C_UDMI(c, t, 14) = C_UDMI(c, t, 0) * C_UDMI(c, t, 12);
            C_UDMI(c, t, 15) = C_UDMI(c, t, 0) * C_UDMI(c, t, 13);

            /* 9. 磁感应强度 UDM16~19 */
            C_UDMI(c, t, 16) = C_UDSI(c, t, 0) / r_safe + C_UDSI_G(c, t, 0)[1];
            C_UDMI(c, t, 17) = C_UDSI(c, t, 1) / r_safe + C_UDSI_G(c, t, 1)[1];
            C_UDMI(c, t, 18) = -C_UDSI_G(c, t, 0)[0];
            C_UDMI(c, t, 19) = -C_UDSI_G(c, t, 1)[0];

            /* ========== 新增：用于和文献定量对比的后处理存储（仅赋值，不改变求解） ========== */
// UDM20：电场总幅值 E = sqrt(Er² + Ex²)  对应图7/图8上半电场云图
            real Er = C_UDMI(c, t, 12);
            real Ex = C_UDMI(c, t, 13);
            real E_mod = sqrt(Ex * Ex + Er * Er);
            C_UDMI(c, t, 20) = E_mod;

            // UDM21：电子数密度 ne，由电导率σ定量换算 对应图8下半电子数密度云图
            real sigma = C_UDMI(c, t, 0);
            real ne;
            if (sigma < 0.1)
                ne = 0.0;
            else
                ne = sigma / (1.602e-19 * 0.0012);
            C_UDMI(c, t, 21) = ne;

            // UDM22：重粒子平动温度Ttr 对应图10上半、图3下半定性对比
            C_UDMI(c, t, 22) = temp;

            // UDM23：径向洛伦兹力备份（绘图专用，原图6上半）
            C_UDMI(c, t, 23) = C_UDMI(c, t, 8);

            // UDM24：焦耳加热率备份（绘图专用，原图6下半）
            C_UDMI(c, t, 24) = C_UDMI(c, t, 7);
        }
        end_c_loop(c, t)
    }
}

/* UDS0 线圈源项 */
DEFINE_SOURCE(source_uds0_coil, c, t, dS, eqn)
{
    real Jc = COIL_CURR / (PI * COIL_R * COIL_R);
    real source = MIU0 * Jc - C_UDMI(c, t, 10);
    dS[eqn] = 0.0;
    return source;
}

/* UDS1 线圈源项 */
DEFINE_SOURCE(source_uds1_coil, c, t, dS, eqn)
{
    real source = -C_UDMI(c, t, 11);
    dS[eqn] = 0.0;
    return source;
}

/* UDS0 等离子体源项 */
DEFINE_SOURCE(source_uds0_plasma, c, t, dS, eqn)
{
    real xc[ND_ND];
    C_CENTROID(xc, c, t);
    real r = xc[1];
    real u = C_U(c, t);
    real v = C_V(c, t);
    if (r < 1e-10) r = 1e-10;

    real source = MIU0 * C_UDMI(c, t, 0) * OMIGA * C_UDSI(c, t, 1)
        - C_UDMI(c, t, 10)
        - MIU0 * C_UDMI(c, t, 0) * (u * C_UDMI(c, t, 1)
            + v * C_UDMI(c, t, 2)
            + v * C_UDSI(c, t, 0) / r);

    dS[eqn] = 0.0;
    return source;
}

/* UDS1 等离子体源项 */
DEFINE_SOURCE(source_uds1_plasma, c, t, dS, eqn)
{
    real xc[ND_ND];
    C_CENTROID(xc, c, t);
    real r = xc[1];
    real u = C_U(c, t);
    real v = C_V(c, t);
    if (r < 1e-10) r = 1e-10;

    real source = -MIU0 * C_UDMI(c, t, 0) * OMIGA * C_UDSI(c, t, 0)
        - C_UDMI(c, t, 11)
        - MIU0 * C_UDMI(c, t, 0) * (u * C_UDMI(c, t, 3)
            + v * C_UDMI(c, t, 4)
            + v * C_UDSI(c, t, 1) / r);

    dS[eqn] = 0.0;
    return source;
}

/* UDS0 空气区域源项 */
DEFINE_SOURCE(source_uds0_air, c, t, dS, eqn)
{
    real source = -C_UDMI(c, t, 10);
    dS[eqn] = 0.0;
    return source;
}

/* UDS1 空气区域源项 */
DEFINE_SOURCE(source_uds1_air, c, t, dS, eqn)
{
    real source = -C_UDMI(c, t, 11);
    dS[eqn] = 0.0;
    return source;
}

/* 轴向动量源项 */
DEFINE_SOURCE(z_potential_Vector, c, t, dS, eqn)
{
    real source = C_UDMI(c, t, 9);
    dS[eqn] = 0.0;
    return source;
}

/* 径向动量源项 */
DEFINE_SOURCE(r_potential_Vector, c, t, dS, eqn)
{
    real source = C_UDMI(c, t, 8);
    dS[eqn] = 0.0;
    return source;
}

/* 能量焦耳热源 */
DEFINE_SOURCE(energy_Joule, c, t, dS, eqn)
{
    real source = C_UDMI(c, t, 7);
    dS[eqn] = 0.0;
    return source;
}