/* ============================================================================
 * nonlte_m1_core.c — M1 简化闭合 2T 物性/源项核心
 *
 * 物理模型见 02_Model/Governing_Equations.md：
 *   ne  : 修正 Saha，电离由 Te 控制，中性数密度由 Th 控制
 *   Qeh : Landau/Burm 弹性交换，电子失去/重粒子获得
 *   sigma: Frost/LRK，sigma(Te,Th,ne)
 *   ke  : 自由电子动理论导热
 *   Sinel: 电子碰撞电离损失（默认关闭，正式仿真前必须确认）
 *
 * UDM 分配：21=Te镜像, 22=Qeh, 23=ne, 24=sigma, 25=H,
 *           26=Sinel, 27=ke, 28=lnLambda, 29=保护标志
 * 编码：UTF-8 with BOM（中文注释可编译）
 * ============================================================================ */
#include "udf.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

extern real air_electrical_conductivity_0_1atm(real temp);

#define M1_KB        1.380649e-23
#define M1_HPLANCK   6.62607015e-34
#define M1_ME        9.1093837015e-31
#define M1_QE        1.602176634e-19
#define M1_EPS0      8.8541878128e-12
#define M1_AMU       1.66053906660e-27
#define M1_MH        (14.5 * M1_AMU)
#define M1_NA        6.02214076e23
#define M1_PI        3.141592653589793
#define M1_K_TO_EV   (M1_KB / M1_QE)

static int    m1_cfg_loaded = 0;
static int    m1_two_t      = 1;
static int    m1_inel       = 0;
static real   m1_chi_ev     = 14.0;
static real   m1_g_ratio    = 2.0;
static real   m1_p_gas      = 10132.5;
static real   m1_te_min     = 300.0;
static real   m1_te_max     = 15000.0;
static real   m1_sigma_floor= 1.0;
static real   m1_exch_scale = 1.0;
static real   m1_q_n2       = 1.0e-19;
static real   m1_q_o2       = 5.0326598e-20;
static real   m1_q_o        = 1.0e-19;
static real   m1_q_n        = 1.0e-19;
/* 组分摩尔分数：原 0.79+0.21+0.05+0.05=1.10，已改为和为 1（C 级工程假设）。 */
static real   m1_x_n2       = 0.74;
static real   m1_x_o2       = 0.20;
static real   m1_x_n        = 0.03;
static real   m1_x_o        = 0.03;
/* 1=UDM7 raw qJ（物理口径，默认）；0=UDM20 限幅源（仅 Gate 数值对照）。
 * QJ_SCALE：Gate C 受控测试用焦耳热缩放（0=纯交换弛豫），热加载可调。
 * QEH_SMOOTH / SIGMA_SMOOTH / NE_SMOOTH：Gate E 数值稳定器，UDM 一阶惯性滤波系数
 *   （1.0=不过滤原行为；0.1=强滤波。稳态收敛后滤波不影响稳态解）。 */
static int    m1_q_source_mode = 1;
static real   m1_qj_scale      = 1.0;
static real   m1_qeh_smooth    = 1.0;
static real   m1_sig_smooth    = 1.0;
static real   m1_ne_smooth     = 1.0;
static int    m1_sigma_mode    = 1;

static void m1_load_config(void)
{
    FILE *fp;
    char line[256], key[96];
    real v;
    if (m1_cfg_loaded) return;
    fp = fopen("nonlte_m1_config.txt", "r");
    if (fp != NULL)
    {
        while (fgets(line, sizeof(line), fp) != NULL)
        {
            if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
            if (sscanf(line, "%95s %lf", key, &v) != 2) continue;
            if      (strcmp(key, "TWO_T_ENABLE") == 0)  m1_two_t       = (int)v;
            else if (strcmp(key, "INEL_ENABLE") == 0)   m1_inel        = (int)v;
            else if (strcmp(key, "E_ION_EV") == 0)      m1_chi_ev      = v;
            else if (strcmp(key, "G_RATIO") == 0)       m1_g_ratio     = v;
            else if (strcmp(key, "P_GAS") == 0)         m1_p_gas       = v;
            else if (strcmp(key, "TE_MIN") == 0)        m1_te_min      = v;
            else if (strcmp(key, "TE_MAX") == 0)        m1_te_max      = v;
            else if (strcmp(key, "SIGMA_FLOOR") == 0)   m1_sigma_floor = v;
            else if (strcmp(key, "EXCHANGE_SCALE") == 0)m1_exch_scale  = v;
            else if (strcmp(key, "Q_N2") == 0)          m1_q_n2        = v;
            else if (strcmp(key, "Q_O2") == 0)          m1_q_o2        = v;
            else if (strcmp(key, "Q_N") == 0)           m1_q_n         = v;
            else if (strcmp(key, "Q_O") == 0)           m1_q_o         = v;
            else if (strcmp(key, "X_N2") == 0)          m1_x_n2        = v;
            else if (strcmp(key, "X_O2") == 0)          m1_x_o2        = v;
            else if (strcmp(key, "X_N") == 0)           m1_x_n         = v;
            else if (strcmp(key, "X_O") == 0)           m1_x_o         = v;
            else if (strcmp(key, "Q_SOURCE_MODE") == 0) m1_q_source_mode = (int)v;
            else if (strcmp(key, "QJ_SCALE") == 0)      m1_qj_scale     = v;
            else if (strcmp(key, "QEH_SMOOTH") == 0)    m1_qeh_smooth   = v;
            else if (strcmp(key, "SIGMA_SMOOTH") == 0)  m1_sig_smooth   = v;
            else if (strcmp(key, "NE_SMOOTH") == 0)     m1_ne_smooth    = v;
            else if (strcmp(key, "SIGMA_MODE") == 0)    m1_sigma_mode   = (int)v;
        }
        fclose(fp);
    }
    m1_cfg_loaded = 1;
}

void m1_ensure_config(void) { m1_load_config(); }
int  m1_is_enabled(void) { m1_load_config(); return m1_two_t; }

static real m1_positive(real v, real fb, real lo, real hi)
{
    if (!(v > lo) || v > hi || v != v) return fb;
    return v;
}

/* 安全读取 Te：优先 UDS2，其次 UDM21 镜像，最后 Th。
 * 初始化阶段 UDS2 可能未分配，必须保护。 */
real m1_get_te(cell_t c, Thread *t)
{
    real Th = C_T(c, t);
    m1_load_config();
    if (!m1_two_t) return Th;
#if !RP_HOST
    {
        Svar sv = SV_UDS_I(2);
        if (SV_ALLOCATED_P(t, sv))
        {
            /* UDS2 stores electron enthalpy per mixture mass:
             * phi = (5/2) ne kB Te / rho.  Use last-iteration ne (UDM23)
             * for the conversion; the lag vanishes at steady state. */
            real phi = C_UDSI(c, t, 2);
            real ne_old = C_UDMI(c, t, 23);
            real rho = C_R(c, t);
            real Te;
            if (!(ne_old > 1.0) || ne_old != ne_old) ne_old = 1.0;
            if (!(rho > 1e-12) || rho != rho) rho = 1.0;
            Te = phi * rho / (2.5 * ne_old * M1_KB);
            if (m1_positive(Te, Th, m1_te_min, m1_te_max) != Th) return Te;
            /* f11 自锁修复（2026-11-28）：phi 换算无效（典型 Te_phi < TE_MIN，
             * 冷区 ne 冻结在旧钳制值导致的量纲病态）时，旧实现回退 UDM21
             * 旧钳制值（可长期钉死在 TE_MAX），造成
             *   Te 钳死 → ne=Saha(Te_max) 冻结 → H∝ne 冻结 →
             *   Qg=H*(Te_phi-Th) ≈ -8e10 W/m3 恒定抽血 → Tg 匀速缓降、I 暴涨
             * （f9 长跑 30000 步二次失稳根因，diag_f9_topcells.py 铁证）。
             * 新实现：回退 Th（冷区 LTE 平衡假设）。电离度自然衰减，
             * ne/H 回落到 Saha(Th)，抽血源消失；热区 Te_phi 正常不受影响。 */
            return Th;
        }
    }
#endif
    {
        real v = C_UDMI(c, t, 21);
        return m1_positive(v, Th, m1_te_min, m1_te_max);
    }
}

/* 修正 Saha：电离由 Te 控制，中性数密度由 Th 控制。
 * 电离势降低做两次定点迭代；异常时退回无降低解。 */
static real m1_saha_ne(real Te, real Th)
{
    real Tt = (Te > 200.0) ? Te : 200.0;
    real Thh = (Th > 200.0) ? Th : 200.0;
    real nh = m1_p_gas / (M1_KB * Thh);
    real base = 2.0 * pow(2.0 * M1_PI * M1_ME * M1_KB * Tt
                          / (M1_HPLANCK * M1_HPLANCK), 1.5) * m1_g_ratio;
    real dchi = 0.0, ne = 1.0, S, arg;
    int k;
    for (k = 0; k < 3; ++k)
    {
        real chi_eff = m1_chi_ev - dchi;
        if (chi_eff < 0.5 * m1_chi_ev) chi_eff = 0.5 * m1_chi_ev;
        arg = chi_eff * M1_QE / (M1_KB * Tt);
        if (arg > 700.0) arg = 700.0;
        S = base * exp(-arg);
        if (!(S > 0.0) || S != S) return 1.0;
        ne = 0.5 * (-S + sqrt(S * S + 4.0 * S * nh));
        if (!(ne > 1.0) || ne > nh) ne = (ne > nh) ? nh : 1.0;
        {
            real denom = ne * (1.0 + Tt / Thh);
            if (denom < 1.0) denom = 1.0;
            real ld = sqrt(M1_EPS0 * M1_KB * Tt / (M1_QE * M1_QE * denom));
            dchi = M1_QE * M1_QE / (4.0 * M1_PI * M1_EPS0 * ld) / M1_QE;
            if (dchi > 0.5 * m1_chi_ev) dchi = 0.5 * m1_chi_ev;
        }
    }
    return ne;
}

static real m1_lnL(real ne, real Te_eV)
{
    real ne_cm3 = ne * 1.0e-6;
    real arg = sqrt((ne_cm3 > 1.0) ? ne_cm3 : 1.0) / ((Te_eV > 1e-6) ? Te_eV : 1e-6);
    real v = 23.0 - log((arg > 1e-30) ? arg : 1e-30);
    return (v < 2.0) ? 2.0 : v;
}

static real m1_nu_ei(real ne, real Te, real *lnL_out)
{
    real Te_eV = Te * M1_K_TO_EV;
    real lnL, nu;
    if (Te_eV < 1e-6) Te_eV = 1e-6;
    lnL = m1_lnL(ne, Te_eV);
    if (lnL_out != NULL) *lnL_out = lnL;
    nu = 2.91e-6 * (ne * 1.0e-6) * lnL / pow(Te_eV, 1.5);
    return (nu > 0.0 && nu == nu) ? nu : 0.0;
}

/* 电子-中性碰撞：中性数密度按 Th，电子热速度按 Te。
 * 组分权重默认 0.74/0.20/0.03/0.03，和为 1（原 1.10 已修正）。
 * N2/N/O 截面为 C 级工程假设，见 M1 物理审查报告。 */
static real m1_nu_en(real Te, real Th, real ne)
{
    real Tt = (Te > 200.0) ? Te : 200.0;
    real Thh = (Th > 200.0) ? Th : 200.0;
    real nh = m1_p_gas / (M1_KB * Thh);
    real nn = nh - ne;
    real sig_eff, vth, wsum;
    if (nn < 0.0) nn = 0.0;
    wsum = m1_x_n2 + m1_x_o2 + m1_x_n + m1_x_o;
    if (!(wsum > 0.0) || wsum != wsum) wsum = 1.0;
    sig_eff = (m1_x_n2 * m1_q_n2 + m1_x_o2 * m1_q_o2
               + m1_x_n * m1_q_n + m1_x_o * m1_q_o) / wsum;
    vth = sqrt(8.0 * M1_KB * Tt / (M1_PI * M1_ME));
    return nn * sig_eff * vth;
}

static real m1_H_coeff(real Te, real Th, real ne, real *lnL_out)
{
    real nuei = m1_nu_ei(ne, Te, lnL_out);
    real nuen = m1_nu_en(Te, Th, ne);
    return 3.0 * M1_ME / M1_MH * ne * M1_KB * (nuei + nuen) * m1_exch_scale;
}

static real m1_ke_coeff(real Te, real Th, real ne)
{
    real nuei = m1_nu_ei(ne, Te, NULL);
    real nuen = m1_nu_en(Te, Th, ne);
    real nu = nuei + nuen;
    real ke;
    if (nu < 1e-30) nu = 1e-30;
    ke = 2.5 * ne * M1_KB * (M1_KB * Te / M1_ME) / nu;
    if (ke < 1e-4) ke = 1e-4;
    if (ke > 1.0e6) ke = 1.0e6;
    return ke;
}

static real m1_sigma_coeff(real Te, real Th, real ne)
{
    real nuei = m1_nu_ei(ne, Te, NULL);
    real nuen = m1_nu_en(Te, Th, ne);
    real sen, sei, s;
    sen = (nuen > 1e-30) ? ne * M1_QE * M1_QE / (M1_ME * nuen) : 1.0e30;
    sei = (nuei > 1e-30) ? ne * M1_QE * M1_QE / (M1_ME * nuei) : 1.0e30;
    if (sen <= 0.0 || sen != sen) sen = 1.0e30;
    if (sei <= 0.0 || sei != sei) sei = 1.0e30;
    s = 1.0 / (1.0 / sen + 1.0 / sei);
    if (!(s > m1_sigma_floor) || s != s) s = m1_sigma_floor;
    if (s > 1.0e6) s = 1.0e6;
    return s;
}

/* 电子碰撞电离损失：N/O 原子密度用解离度工程近似。
 * 正式仿真若 INEL_ENABLE=1，必须在报告中标注该近似的等级。 */
static real m1_sinel_coeff(real Te, real Th, real ne)
{
    real nh, alpha, nN, nO, kN, kO, rN, rO, S;
    real Tt = (Te > 300.0) ? Te : 300.0;
    real Thh = (Th > 300.0) ? Th : 300.0;
    if (!m1_inel) return 0.0;
    nh = m1_p_gas / (M1_KB * Thh);
    alpha = (Thh - 4000.0) / 5000.0;
    if (alpha < 0.0) alpha = 0.0;
    if (alpha > 1.0) alpha = 1.0;
    nN = 0.79 * nh * alpha;
    nO = 0.21 * nh * alpha;
    kN = 1.1e32 * pow(Tt, -3.14) * exp(-1.69e5 / Tt) / (M1_NA * 1.0e6);
    kO = 3.6e31 * pow(Tt, -2.91) * exp(-1.58e5 / Tt) / (M1_NA * 1.0e6);
    rN = kN * ne * nN;
    rO = kO * ne * nO;
    S = rN * 14.534 * M1_QE + rO * 13.618 * M1_QE;
    if (!(S > 0.0) || S != S || S > 1.0e12) S = 0.0;
    return S;
}

/* 在 ADJUST 中统一更新热力学状态，写入诊断 UDM；返回 sigma 给 UDM0。 */
real m1_update_state(cell_t c, Thread *t)
{
    real Te, Th, ne, H, lnL = 2.0, Qeh, ke, sig, Sinel;
    real guard = 0.0;
    m1_load_config();
    Th = C_T(c, t);
    Te = m1_get_te(c, t);
    ne = m1_saha_ne(Te, Th);
    /* NE_SMOOTH：ne 一阶惯性滤波（Gate E 稳定器）。Saha 对 Te 指数敏感
     * （Te 每 +100K 电离度约 +25%），显式耦合下 sigma->qJ->Te 正反馈
     * 增益过高；滤波把敏感度降到可控（0.05 即每步 ne 最多变 5%）。
     * 稳态时 target==old 不影响解。UDM23 同时是 ne 的存储位。 */
    {
        real ne_target = ne;
        real ne_old = C_UDMI(c, t, 23);
        if (!(ne_old > 1.0) || ne_old != ne_old) ne_old = ne_target;
        ne = ne_old + m1_ne_smooth * (ne_target - ne_old);
    }
    H  = m1_H_coeff(Te, Th, ne, &lnL);
    {
        /* Gate E 数值稳定器：Qeh/sigma 一阶惯性滤波。
         * new = old + alpha*(target-old)；alpha=1.0 即原行为。
         * 稳态时 target==old，滤波不影响稳态解。 */
        real qeh_target = H * (Te - Th);
        real qeh_old = C_UDMI(c, t, 22);
        if (!(qeh_old == qeh_old)) qeh_old = qeh_target;
        Qeh = qeh_old + m1_qeh_smooth * (qeh_target - qeh_old);
        /* Te 大幅回落时目标 Qeh 可为负（电子重吸收热量），保留符号物理 */
    }
    ke = m1_ke_coeff(Te, Th, ne);
    sig = m1_sigma_coeff(Te, Th, ne);
    Sinel = m1_sinel_coeff(Te, Th, ne);
    /* LTE 一致性校准（2026-11-28 Gate E 前置）：
     * 模型碰撞频率版 sigma 在 ICP 典型温度比 E19 校准查表低约 10 倍
     * （Te=Th=9040K 时模型 ~300 vs 查表 3495），导致 LTE->2T 切换
     * 即为 10 倍扰动，功率闭环必失稳（E1 实测）。
     * 依据极限一致性：Te=Th 时 sigma 必须退化为查表值。
     * 实现：scale = sigma_table(Th) / sigma_model(Th,Th,ne_lte)，
     * sigma_out = sigma_model(Te,Th,ne) * scale。Te=Th 时精确回表，
     * Te≠Th 时保留 2T 模型修正比。 */
    {
        real ne_lte = m1_saha_ne(Th, Th);
        real s_m1_lte = m1_sigma_coeff(Th, Th, ne_lte);
        real s_ref = air_electrical_conductivity_0_1atm(Th);
        if (!(s_ref > 1.0) || s_ref != s_ref) s_ref = 1.0;
        if (!(s_m1_lte > 1.0e-6) || s_m1_lte != s_m1_lte)
            s_m1_lte = 1.0e-6;
        sig *= s_ref / s_m1_lte;
        /* Gate E 数值稳定器：sigma 惯性滤波（qJ∝sigma，防一步突变） */
        {
            real sig_old = C_UDMI(c, t, 24);
            if (!(sig_old == sig_old) || sig_old <= 0.0) sig_old = sig;
            sig = sig_old + m1_sig_smooth * (sig - sig_old);
            if (sig < m1_sigma_floor) sig = m1_sigma_floor;
        }
        /* 非 LTE 偏离钳制（Gate E 稳定器）：ICP 非 LTE 区 sigma 对查表值
         * 的偏离物理上有限（数倍以内），钳制到 [0.5,2]x s_ref 切断
         * Saha 正反馈（Th 局部升高 -> ne 指数升 -> sigma 升 -> qJ 升
         * -> Th 再升）。Te=Th 时 sig=s_ref 精确回表，钳制不改变 LTE。 */
        if (sig > 2.0 * s_ref) sig = 2.0 * s_ref;
        if (sig < 0.5 * s_ref) sig = 0.5 * s_ref;
    }
    /* SIGMA_MODE=0（Gate E 隔离实验）：sigma 纯 E19 查表规则
     * （Th<4550K -> 1 S/m；否则查表），与 E19 逐位相同，用于隔离
     * A 方程塌缩/爆炸的成因。Te/ne/Qeh/H 等其余 2T 链照常运行。 */
    if (m1_sigma_mode == 0)
    {
        real s_lte;
        if (Th < 4550.0) s_lte = 1.0;
        else
        {
            s_lte = air_electrical_conductivity_0_1atm(Th);
            if (!(s_lte > 1.0) || s_lte != s_lte) s_lte = 1.0;
        }
        sig = s_lte;
    }
    if (sig <= m1_sigma_floor) guard += 1.0;
    if (!(Te > m1_te_min) || Te > m1_te_max) guard += 10.0;
    C_UDMI(c, t, 21) = Te;
    C_UDMI(c, t, 22) = Qeh;
    C_UDMI(c, t, 23) = ne;
    C_UDMI(c, t, 24) = sig;
    C_UDMI(c, t, 25) = H;
    C_UDMI(c, t, 26) = Sinel;
    C_UDMI(c, t, 27) = ke;
    C_UDMI(c, t, 28) = lnL;
    C_UDMI(c, t, 29) = guard;
    /* Gate C 调试采样：每 20000 次调用打印一行，定位 Te 钳制是否失效 */
    {
        static long dbg_n = 0;
        dbg_n++;
        if (dbg_n % 20000 == 1)
        {
            real phi_dbg = C_UDSI(c, t, 2);
            real neold = C_UDMI(c, t, 23);
            real rho_dbg = C_R(c, t);
            Message0("[M1DBG] Th=%g Te=%g ne=%.4e neold=%.4e phi=%.4e rho=%.4g "
                     "H=%.4e Qeh=%.4e sig=%.4e guard=%g\n",
                     Th, Te, ne, neold, phi_dbg, rho_dbg, H, Qeh, sig, guard);
        }
    }
    return sig;
}

/* 供 UDS 源项/扩散宏读取，避免在 source 中再次推公式。 */
real m1_qeh_cell(cell_t c, Thread *t) { return C_UDMI(c, t, 22); }
real m1_H_cell(cell_t c, Thread *t) { return C_UDMI(c, t, 25); }
real m1_sinel_cell(cell_t c, Thread *t) { return C_UDMI(c, t, 26); }
real m1_ne_cell(cell_t c, Thread *t) { return C_UDMI(c, t, 23); }
real m1_ke_cell(cell_t c, Thread *t) { return C_UDMI(c, t, 27); }

/* 电子方程焦耳热源：默认 UDM7 raw qJ；Q_SOURCE_MODE=0 时取 UDM20 限幅源。
 * 全部乘 QJ_SCALE（Gate C 受控测试，默认 1.0 不影响正式仿真）。 */
real m1_q_source_cell(cell_t c, Thread *t)
{
    real q;
    m1_load_config();
    q = (m1_q_source_mode == 1) ? C_UDMI(c, t, 7) : C_UDMI(c, t, 20);
    if (!(q > 0.0) || q != q) q = 0.0;
    return q * m1_qj_scale;
}
