/* ============================================================================
 * nonlte_m1_uds.c — UDS2 电子能量 PDE 的 Fluent 宏（修正版）
 *
 * 物理方程：
 *   d(3/2 ne kB Te)/dt + div(u * 5/2 ne kB Te)
 *     = div(k_e grad Te) + qJ - Qeh - Sinel
 *
 * 实现变量：UDS2 = phi = (5/2) ne kB Te / rho  [J/kg]
 *   - 使用 Fluent 默认质量通量 rho*u，保证通量场无散（官方 UDS_FLUX 要求）；
 *   - u_e = (3/5) rho*phi，故 DEFINE_UDS_UNSTEADY 系数为 (3/5)rho，
 *     原先用 1.5*ne*kB 是量纲错误，已修正；
 *   - 用 DEFINE_DIFFUSIVITY 把 k_e grad Te 转成 Gamma grad phi；
 *   - 用 DEFINE_SOURCE 提供 qJ - Qeh - Sinel，dS 对 phi 线性化。
 *
 * 稳态解与 phi/Te 变量转换中的 ne/rho 滞后无关；瞬态与 grad(ne/rho) 项为近似。
 * 编码：UTF-8 with BOM
 * ============================================================================ */
#include "udf.h"
#include <math.h>

#define M1_KB 1.380649e-23

extern real m1_get_te(cell_t c, Thread *t);
extern real m1_ne_cell(cell_t c, Thread *t);
extern real m1_ke_cell(cell_t c, Thread *t);
extern real m1_qeh_cell(cell_t c, Thread *t);
extern real m1_H_cell(cell_t c, Thread *t);
extern real m1_sinel_cell(cell_t c, Thread *t);
extern real m1_q_source_cell(cell_t c, Thread *t);
extern real m1_update_state(cell_t c, Thread *t);

/* 稳态算例不需要真实 dt；用 1 s 仅控制伪瞬态速度。
 * u_e = (3/5) rho*phi，故瞬态系数为 0.6*rho，量纲 kg。
 * Gate A 修复：伪瞬态模式下 SV_UDSI_M1 存储可能未分配（首迭代），
 * 无守卫访问 C_STORAGE_R 会 SIGSEGV（node 端 solver_update 崩溃栈实证）。
 * 与同目录 main_udf_m1.c 的 safe_udsg 同款守卫模式。 */
DEFINE_UDS_UNSTEADY(uds_unsteady_te, c, t, i, apu, su)
{
    real phi_old = 0.0, rho, ce, V;
# if !RP_HOST
    {
        Svar svm = SV_UDSI_M1(2);
        if (SV_ALLOCATED_P(t, svm))
            phi_old = C_STORAGE_R(c, t, svm);
        else
            phi_old = C_UDSI(c, t, 2);  /* 未分配时用当前值兜底 */
    }
# endif
    if (!(phi_old >= 0.0) || phi_old != phi_old) phi_old = 0.0;
    rho = C_R(c, t);
    if (!(rho > 1e-12) || rho != rho) rho = 1.0;
    ce = 0.6 * rho;
    V = C_VOLUME(c, t);
    *apu = -ce * V;
    *su  =  ce * V * phi_old;
}

/* Gamma grad(phi) = k_e grad(Te)
 * phi = (5/2) ne kB Te / rho  =>  grad Te = 2 rho/(5 ne kB) grad phi
 * 因此 Gamma = k_e * 2 rho/(5 ne kB)，单位 kg/(m s)，与 Fluent UDS 一致。 */
DEFINE_DIFFUSIVITY(diff_te_m1, c, t, i)
{
    real ke = m1_ke_cell(c, t);
    real ne = m1_ne_cell(c, t);
    real rho = C_R(c, t);
    real gamma;
    if (!(ke > 0.0) || ke != ke) ke = 1.0e-4;
    if (!(ne > 1.0) || ne != ne) ne = 1.0;
    if (!(rho > 1e-12) || rho != rho) rho = 1.0;
    gamma = ke * 2.0 * rho / (5.0 * ne * M1_KB);
    if (!(gamma > 1e-12) || gamma != gamma) gamma = 1.0e-12;
    /* Gate E 前置（2026-11-28）：旧上限 1e12 形同虚设——ne floor=1 的
     * 冷区格子 gamma 高达 1e18（热区仅 ~0.04），成为电子能量黑洞，
     * 把热区 Te 抽到 ~6100K（远低于 Th），Te 场被钉死在假平衡。
     * 热区物理 gamma 量级 0.01–0.1，上限取 1.0 封顶即可。 */
    if (gamma > 1.0) gamma = 1.0;
    return gamma;
}

DEFINE_SOURCE(src_electron_m1, c, t, dS, eqn)
{
    real qJ, H, ne, rho, phi, Th, K;
    qJ = m1_q_source_cell(c, t);  /* 默认 UDM7 raw；Q_SOURCE_MODE=0 才用 UDM20 */
    H = m1_H_cell(c, t);
    ne = m1_ne_cell(c, t);
    rho = C_R(c, t);
    Th = C_T(c, t);
    if (!(H > 0.0) || H != H) H = 0.0;
    if (!(ne > 1.0) || ne != ne) ne = 1.0;
    if (!(rho > 1e-12) || rho != rho) rho = 1.0;
    /* Gate E 定案修复（2026-11-28）：源项对 phi 严格线性化。
     * 旧实现：汇 = UDM22（Qeh 惯性滤波滞后值，其中 Te 经 m1_get_te
     * 回退链取得）——源与雅可比脱钩，phi 被显式 Qeh 拉负
     * （f5 实测热区 55% 格子 phi<0），Te 回退镜像自持，电子方程失效。
     * 新实现：Te_phi 直接由当前 phi 换算（不钳制、不回退），
     * Qeh_phi = K*phi - H*Th 严格线性于 phi（K = H*rho/(2.5*ne*KB)），
     * 源 = qJ - K*phi + H*Th，雅可比 dS = -K 精确。
     * 源结构 qJ + H*Th > 0 保证稳态 phi > 0（Helmholtz 良态）。
     * 稳态时 Te_phi 收敛后与 UDM22 口径一致（守恒恢复）。 */
    phi = C_UDSI(c, t, 2);
    K = H * rho / (2.5 * ne * M1_KB);
    dS[eqn] = -K;
    return qJ - K * phi + H * Th;
}

/* 初始化：先写 UDM21=Th，调用物性更新得到 ne，再写 UDS2=phi。 */
DEFINE_INIT(init_te_m1, d)
{
#if !RP_HOST
    Thread *t;
    cell_t c;
    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            real Th = C_T(c, t);
            real ne, rho;
            C_UDMI(c, t, 21) = Th;
            m1_update_state(c, t);
            ne = C_UDMI(c, t, 23);
            rho = C_R(c, t);
            if (!(ne > 1.0) || ne != ne) ne = 1.0;
            if (!(rho > 1e-12) || rho != rho) rho = 1.0;
            C_UDSI(c, t, 2) = 2.5 * ne * M1_KB * Th / rho;
        }
        end_c_loop(c, t)
    }
#endif
}
