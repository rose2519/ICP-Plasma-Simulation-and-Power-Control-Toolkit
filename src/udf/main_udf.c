
#include "udf.h"
#include <math.h>
#include <stdio.h>

/* External function: 0.1 atm air electrical conductivity lookup */
extern real air_electrical_conductivity_0_1atm(real temp);

/* ====================== Power control parameters ====================== */
#define P_TARGET          30000.0    /* 目标焦耳功率 (W) */
#define I_MAX             20000.0    /* 电流硬上限 (A) */
#define T_MAX_PROTECT     10000.0    /* 过温保护阈值 (K) */

static real I_coil = 600;            /* 线圈电流初值 (A) */
/* 上一步计算功率 P_c^{n-1}，初值取目标功率：使点火初期（实际功率远低于
   目标）被判为"下降"，从而走小步增电流分支去点火。 */
static real Pc_prev = P_TARGET;
static int  log_counter = 0;         /* 打印节流计数器：每 100 步输出一次 */
/* ===================================================================== */

/* Centerline seed-conductivity scheme:
   r < 0.0375 m and T < 4550 K: sigma = 1 S/m.
   Otherwise, use the conductivity lookup table. */

DEFINE_ADJUST(my_adjust, d)
{
    real OMIGA = 10.68e6;
    Thread* t;
    cell_t c;

    real P_total = 0.0;
    real max_temp = 0.0;
    real beta = 0.0;

    /* Calculate conductivity, field quantities, Joule heating,
       and maximum temperature. */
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

            if (r < 1e-10)
                r = 1e-10;

            /* Conductivity seed strategy */
            if (r < 0.0375 && temp < 4550.0)
            {
                C_UDMI(c, t, 0) = 1.0;
            }
            else
            {
                C_UDMI(c, t, 0) =
                    air_electrical_conductivity_0_1atm(temp);
            }

            /* Existing electromagnetic field derivatives */
            C_UDMI(c, t, 1) = C_UDSI_G(c, t, 0)[0];
            C_UDMI(c, t, 2) = C_UDSI_G(c, t, 0)[1];
            C_UDMI(c, t, 3) = C_UDSI_G(c, t, 1)[0];
            C_UDMI(c, t, 4) = C_UDSI_G(c, t, 1)[1];

            /* 把当前线圈电流写入 UDM-5，便于运行中观察电流变化 */
            C_UDMI(c, t, 5) = I_coil;

            C_UDMI(c, t, 6) =
                C_UDSI(c, t, 0) * C_UDSI(c, t, 0)
                + C_UDSI(c, t, 1) * C_UDSI(c, t, 1);

            /* Joule heating power density */
            C_UDMI(c, t, 7) =
                0.5 * C_UDMI(c, t, 0)
                * OMIGA * OMIGA * C_UDMI(c, t, 6);

            /* Existing Lorentz-force expressions */
            C_UDMI(c, t, 8) =
                -0.5 * OMIGA * C_UDMI(c, t, 0)
                * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[1]
                    - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[1]);

            C_UDMI(c, t, 9) =
                -0.5 * OMIGA * C_UDMI(c, t, 0)
                * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[0]
                    - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[0]);

            C_UDMI(c, t, 10) =
                C_UDSI(c, t, 0) / (r * r);

            C_UDMI(c, t, 11) =
                C_UDSI(c, t, 1) / (r * r);

            C_UDMI(c, t, 12) = OMIGA * C_UDSI(c, t, 1);
            C_UDMI(c, t, 13) = -OMIGA * C_UDSI(c, t, 0);

            C_UDMI(c, t, 14) =
                C_UDMI(c, t, 0) * C_UDMI(c, t, 12);

            C_UDMI(c, t, 15) =
                C_UDMI(c, t, 0) * C_UDMI(c, t, 13);

            /* Bz */
            C_UDMI(c, t, 16) =
                C_UDSI(c, t, 0) / r + C_UDSI_G(c, t, 0)[1];

            C_UDMI(c, t, 17) =
                C_UDSI(c, t, 1) / r + C_UDSI_G(c, t, 1)[1];

            /* Br */
            C_UDMI(c, t, 18) = -C_UDSI_G(c, t, 0)[0];
            C_UDMI(c, t, 19) = -C_UDSI_G(c, t, 1)[0];

            /* Total Joule power: original all-cell integration */
            P_total += C_UDMI(c, t, 7) * C_VOLUME(c, t);

            /* Track maximum temperature */
            if (temp > max_temp)
                max_temp = temp;
        }
        end_c_loop(c, t)
    }

    /* ====================== Closed-loop power control (Fig.4 三档 beta) ====================== */
    if (P_total > 1e-6)
    {
        real new_I;

        /* Fig.4：系数 beta 按"当前功率 vs 目标 vs 上一步"三档条件判断 */
        if (P_total < P_TARGET && P_total < Pc_prev)
            beta = 0.0001;   /* 低于目标且下降 -> 小步救援 */
        else if (P_total >= P_TARGET && P_total >= Pc_prev)
            beta = 1.0;      /* 达标且上升 -> 大步回调 */
        else
            beta = 0.0;      /* 趋势向好 -> 冻结 */

        /* 增量式电流更新：I^{n+1} = I^n + beta*(P/Pc^n - 1)*I^n */
        new_I = I_coil + beta * (P_TARGET / P_total - 1.0) * I_coil;

        /* 过温保护（安全网）：温度爆表时电流只许降不许升 */
        if (max_temp > T_MAX_PROTECT && new_I > I_coil)
            new_I = I_coil;

        /* 硬电流上限 */
        if (new_I > I_MAX)
            new_I = I_MAX;

        /* 安全下限 */
        if (new_I < 0.0)
            new_I = 0.0;

        I_coil = new_I;
    }

    /* 记录本步功率，供下一步比较 */
    Pc_prev = P_total;

    /* 节流打印：每 100 步输出一行，避免刷屏看不清 */
    log_counter++;
    if (log_counter >= 100)
    {
        printf("[Power Control] Tmax=%.0f K | P=%.1f W | Target=%.0f W | "
            "beta=%.4f | I=%.1f A\n",
            max_temp, P_total, P_TARGET, beta, I_coil);
        log_counter = 0;
    }
}

/***********************************************/
/* UDS0 coil source */
DEFINE_SOURCE(source_uds0_coil, c, t, dS, eqn)
{
    real source;
    real PI = 3.1415926;
    real miu = 1.2567e-6;
    real R = 0.004;
    real Ic = I_coil;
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

    if (r < 1e-10)
        r = 1e-10;

    source =
        miu * C_UDMI(c, t, 0) * OMIGA * C_UDSI(c, t, 1)
        - C_UDMI(c, t, 10)
        - miu * C_UDMI(c, t, 0)
        * (u * C_UDMI(c, t, 1)
            + v * C_UDMI(c, t, 2)
            + v * C_UDSI(c, t, 0) / r);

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

    if (r < 1e-10)
        r = 1e-10;

    source =
        -miu * C_UDMI(c, t, 0) * OMIGA * C_UDSI(c, t, 0)
        - C_UDMI(c, t, 11)
        - miu * C_UDMI(c, t, 0)
        * (u * C_UDMI(c, t, 3)
            + v * C_UDMI(c, t, 4)
            + v * C_UDSI(c, t, 1) / r);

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

/***********************************************/
DEFINE_SOURCE(r_potential_Vector, c, t, dS, eqn)
{
    real source;

    source = C_UDMI(c, t, 8);

    dS[eqn] = 0.0;
    return source;
}

/***********************************************/
DEFINE_SOURCE(energy_Joule, c, t, dS, eqn)
{
    real source;

    source = C_UDMI(c, t, 7);

    dS[eqn] = 0.0;
    return source;
}