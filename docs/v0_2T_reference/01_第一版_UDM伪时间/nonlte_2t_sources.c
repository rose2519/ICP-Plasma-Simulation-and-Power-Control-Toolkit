/* ============================================================================
 * nonlte_2t_sources.c — 2T 模型的 Fluent 源项 / UDF Hooks
 *
 * UDS2 = Te [K]。Fluent UDS 标准方程:
 *     d(rho*phi)/dt + div(rho*u*phi) = div(Gamma*grad(phi)) + S
 * 取 phi=Te, Gamma=k_e/cp_ref [kg/(m s)], S=(q_J - Q_eh - Q_loss)/cp_ref
 * => 等价于 rho*cp_ref*(...) = div(k_e grad Te) + q_J - Q_eh - Q_loss
 * 【稳态解与 cp_ref 无关】，cp_ref 仅缩放瞬态响应速度。
 *
 * 能量通路: q_J -> UDS2(电子) -> Q_eh -> 重粒子能量方程
 *   - energy_Joule_2t: 2T 模式返回 0（焦耳热不再直接加热重粒子）
 *   - source_eh_heavy: 重粒子获得 +Q_eh
 *   - source_electron_energy: 电子获得 q_J、失去 Q_eh 与 Q_loss
 *   - diff_electron_k: UDS2 扩散系数 k_e/cp_ref
 *
 * UDM 分配: 21=Te, 22=Th, 23=Q_eh, 24=ne, 25=dT=Te-Th, 26=H[W/m3K]
 * ============================================================================ */

#include "udf.h"
#include <math.h>

/* 来自 nonlte_2t_core.c */
extern real  nl_get_Te(cell_t c, Thread *t);
extern real  nl_update_ne(cell_t c, Thread *t, real Te);
extern real  nl_update_exchange(cell_t c, Thread *t, real Te, real Th, real ne);
extern real  nl_electron_k_cell(cell_t c, Thread *t);
extern real  nl_exchange_H_public(real Te, real ne);
extern real  nl_update_ne(cell_t c, Thread *t, real Te);
extern void  nl_ensure_config(void);
extern int   nl_is_enabled(void);
extern int   nl_uds_mode(void);
extern real  nl_q_loss_frac_value(void);

/* 参考比热 [J/(kg K)]：取 Fluent 材料 CP（来自 air_cp UDF）。
 * 加下限防止低温/奇异单元除零。 */
static real nl_cp_ref(cell_t c, Thread *t)
{
    real cp = C_CP(c, t);
    if (!(cp > 1.0) || cp != cp) return 1000.0;  /* NaN/异常回落 */
    if (cp > 1.0e6) cp = 1.0e6;
    return cp;
}

/* ---------------------------------------------------------------------------
 * DEFINE_SOURCE: source_electron_energy (UDS2 电子能量方程)
 * 返回 S = (q_J - Q_eh - Q_loss) / cp_ref   [kg K / (m^3 s)]
 * --------------------------------------------------------------------------- */
DEFINE_SOURCE(source_electron_energy, c, t, dS, eqn)
{
    real Te, Th, ne, qJ, Qeh, cpr, S;
    nl_ensure_config();

    if (!nl_is_enabled())
    {
        dS[eqn] = 0.0;
        return 0.0;                 /* LTE 模式：UDS2 不参与能量 */
    }

    nl_ensure_config();
    Th  = C_T(c, t);
    Te  = nl_get_Te(c, t);
    ne  = nl_update_ne(c, t, Te);

    /* q_J 取限幅后的 UDM20（与能量方程一致），真值在 UDM7 */
    qJ  = C_UDMI(c, t, 20);
    Qeh = nl_update_exchange(c, t, Te, Th, ne);   /* 写入 UDM22 */

    cpr = nl_cp_ref(c, t);
    S = (qJ - Qeh - nl_q_loss_frac_value() * qJ) / cpr;

    /* 【E13】UDS 模式：迭代中 UDS2 已分配，可安全读；把 Te 镜像到 UDM21
     * 供 ADJUST 的电导率 hook 使用（避免 ADJUST 在初始化阶段读 UDS2 野指针）。 */
    if (nl_uds_mode())
        C_UDMI(c, t, 21) = Te;

    /* 隐式阻尼：dS/dTe = -H/cp_ref (<0 稳定)，H 现算不存 UDM */
    dS[eqn] = -nl_exchange_H_public(Te, ne) / cpr;
    return S;
}

/* ---------------------------------------------------------------------------
 * DEFINE_SOURCE: source_eh_heavy (重粒子能量方程获得 +Q_eh)
 * 返回 +Q_eh [W/m^3]（Fluent 原生能量方程源项单位 W/m^3）
 * --------------------------------------------------------------------------- */
DEFINE_SOURCE(source_eh_heavy, c, t, dS, eqn)
{
    real Qeh;
    nl_ensure_config();
    if (!nl_is_enabled())
    {
        dS[eqn] = 0.0;
        return 0.0;
    }
    Qeh = C_UDMI(c, t, 22);   /* 由 ADJUST 主循环写入 (UDM22) */
    /* dQeh/dTh = -H (<0 稳定)，H 现算不存 UDM */
    {
        real Te = nl_get_Te(c, t);
        real ne = nl_update_ne(c, t, Te);
        dS[eqn] = -nl_exchange_H_public(Te, ne);
    }
    return Qeh;
}

/* ---------------------------------------------------------------------------
 * DEFINE_DIFFUSIVITY: diff_electron_k (UDS2 的 Gamma = k_e/cp_ref)
 * --------------------------------------------------------------------------- */
DEFINE_DIFFUSIVITY(diff_electron_k, c, t, i)
{
    real cpr;
    nl_ensure_config();
    if (!nl_is_enabled()) return 1.0;
    cpr = nl_cp_ref(c, t);
    return nl_electron_k_cell(c, t) / cpr;
}

/* ---------------------------------------------------------------------------
 * DEFINE_INIT / 初值钩子：Te = Th（从 LTE 场继承）
 * 说明：初值也可在 Fluent 里用 Expression 初始化 UDS2 = Temperature，
 *       这里提供 UDF 版本作为备选。
 * --------------------------------------------------------------------------- */
DEFINE_INIT(init_electron_temp, d)
{
#if !RP_HOST
    Thread *t;
    cell_t c;
    nl_ensure_config();
    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            C_UDMI(c, t, 21) = C_T(c, t);   /* Te 初值 = Th */
        }
        end_c_loop(c, t)
    }
#endif
}
