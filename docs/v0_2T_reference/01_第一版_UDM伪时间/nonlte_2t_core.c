/* ============================================================================
 * nonlte_2t_core.c  —  最小可行两温度(2T)非平衡 ICP 核心模块
 *
 * 物理模型（见 03_Minimal_2T_Model/model_design_v1.md）：
 *   - 电子温度 Te 存于 UDS2（K）
 *   - 重粒子温度 Th = Fluent C_T
 *   - 焦耳热先 100% 沉积到电子，再经有限速率 Q_eh 传给重粒子
 *   - Q_eh = (3 me/mh) * ne * kB * (Te-Th) * (nu_ei + nu_en)  [W/m^3]
 *
 * 设计原则：
 *   1. 全部开关由 nonlte_config.txt 控制，可一键退回 LTE（TWO_T_ENABLE=0）
 *   2. 所有新增量写入 UDM21..UDM25 供监测
 *   3. 参数有据可查，简化项显式标注，不伪造物性
 *   4. UTF-8 with BOM 保存（中文注释保留，MSVC 需 BOM 才能编译中文注释）
 *
 * 依赖：air_electrical_conductivity_0_1atm(T)（来自 air_property UDF）
 * ============================================================================ */

#include "udf.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

/* ---------------- 物理常数 (CODATA 2018, SI) ---------------- */
#define NL_KB          1.380649e-23      /* Boltzmann [J/K] */
#define NL_HPLANCK     6.62607015e-34    /* Planck [J s] */
#define NL_ME          9.1093837015e-31  /* electron mass [kg] */
#define NL_ECHARGE     1.602176634e-19   /* elementary charge [C] */
#define NL_EPS0        8.8541878128e-12  /* vacuum permittivity */
#define NL_AMU         1.66053906660e-27 /* atomic mass unit */
#define NL_MHEAVY      (14.5 * NL_AMU)   /* effective heavy mass (N/O) [kg] */
#define NL_OMEGA       10.68e6           /* RF angular frequency [rad/s] */
/* K -> eV 换算: E[eV] = T[K] * kB / e。
 * 【E10 修复 2026-11-23】此前误写为 T*e/kB（量纲倒置，放大 1e8 倍），
 * 使库仑碰撞频率被压制约 1e11 倍、交换系数 H 偏小 30~190 倍，是 Te 冲顶的根因。 */
#define NL_K_TO_EV     (NL_KB / NL_ECHARGE)

/* ---------------- 配置默认值（可被 nonlte_config.txt 覆盖） ---------------- */
static int    nl_two_t_enable   = 1;      /* 1=启用2T, 0=退回LTE */
static int    nl_ne_mode        = 0;      /* 0=Saha(Te), 1=由sigma反推 */
static real   nl_e_ion_ev       = 14.0;   /* 空气有效电离能 [eV] */
static real   nl_sigma_en       = 1.0e-19;/* e-neutral 动量截面 [m^2] */
static real   nl_g_ratio        = 2.0;    /* Saha 统计权重比 */
static real   nl_k_e_factor     = 1.0;    /* 电子热导系数倍数（敏感性用） */
static real   nl_q_loss_frac    = 0.0;    /* 电子能量损失占比（辐射等） */
static real   nl_exchange_scale = 1.0;    /* Q_eh 强度缩放（敏感性用，1=物理值） */
static real   nl_te_min         = 300.0;  /* Te 下限 */
static real   nl_te_max         = 30000.0;/* Te 上限 */
static real   nl_p_gas          = 0.1 * 101325.0; /* 0.1 atm [Pa] */
static int    nl_diff_enable    = 1;      /* 电子热输运开关（DIFFUSION_ENABLE 可覆盖） */
/* 【15_2T_Reconstruction·2026-11-24】真PDE模式：
 *   0=第一版 UDM21+ADJUST伪时间推进（保留，向后兼容）
 *   1=Te由Fluent原生UDS2输运方程求解，UDM21仅作诊断镜像 */
static int    nl_uds_solver_mode = 0;
static int    nl_cfg_loaded     = 0;

/* ---------------- 配置读取（标准 C fopen，热配置） ---------------- */
static void nl_load_config(void)
{
    FILE *fp;
    char line[256], key[80];
    real v;
    if (nl_cfg_loaded) return;
    fp = fopen("nonlte_config.txt", "r");
    if (fp == NULL) { nl_cfg_loaded = 1; return; }
    while (fgets(line, sizeof(line), fp) != NULL)
    {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
        if (sscanf(line, "%79s %lf", key, &v) != 2) continue;
        if      (strcmp(key, "TWO_T_ENABLE") == 0)    nl_two_t_enable   = (int)v;
        else if (strcmp(key, "NE_MODE") == 0)         nl_ne_mode        = (int)v;
        else if (strcmp(key, "E_ION_EV") == 0)        nl_e_ion_ev       = v;
        else if (strcmp(key, "SIGMA_EN") == 0)        nl_sigma_en       = v;
        else if (strcmp(key, "G_RATIO") == 0)         nl_g_ratio        = v;
        else if (strcmp(key, "K_E_FACTOR") == 0)      nl_k_e_factor     = v;
        else if (strcmp(key, "Q_LOSS_FRAC") == 0)     nl_q_loss_frac    = v;
        else if (strcmp(key, "EXCHANGE_SCALE") == 0)  nl_exchange_scale = v;
        else if (strcmp(key, "TE_MIN") == 0)          nl_te_min         = v;
        else if (strcmp(key, "TE_MAX") == 0)          nl_te_max         = v;
        else if (strcmp(key, "P_GAS") == 0)           nl_p_gas          = v;
        else if (strcmp(key, "DIFFUSION_ENABLE") == 0) nl_diff_enable   = (int)v;
        else if (strcmp(key, "UDS_SOLVER_MODE") == 0)  nl_uds_solver_mode = (int)v;
    }
    fclose(fp);
    nl_cfg_loaded = 1;
}

/* ---------------- 工具：Saha 电子密度 [1/m^3] ----------------
 * ne^2/(n_tot-ne) = S(Te); 解二次方程。
 * n_tot = p/(kB*T)（理想气体，质量密度由 air_density UDF 另算，此处用数密度）
 * 【简化】空气按有效单原子处理，有效电离能 nl_e_ion_ev。
 */
static real nl_saha_ne(real Te)
{
    real T = (Te < 200.0) ? 200.0 : (Te > 50000.0 ? 50000.0 : Te);
    real n_tot = nl_p_gas / (NL_KB * T);
    real S = pow(2.0 * 3.141592653589793 * NL_ME * NL_KB * T
                 / (NL_HPLANCK * NL_HPLANCK), 1.5);
    S *= nl_g_ratio * exp(-nl_e_ion_ev * NL_ECHARGE / (NL_KB * T));
    if (S <= 0.0) return 1.0;
    return 0.5 * (-S + sqrt(S * S + 4.0 * S * n_tot));
}

/* ---------------- 工具：库仑对数 lnΛ (NRL, Te<10Z eV) ---------------- */
static real nl_coulomb_lnL(real ne, real Te_eV)
{
    real ne_cm3 = ne * 1.0e-6;
    real arg = sqrt((ne_cm3 > 1.0) ? ne_cm3 : 1.0) / ((Te_eV > 1e-6) ? Te_eV : 1e-6);
    real lnL = 23.0 - log((arg > 1e-30) ? arg : 1e-30);
    return (lnL < 2.0) ? 2.0 : lnL;
}

/* ---------------- 工具：电子->重粒子能量交换系数 [W/(m^3 K)] ----------------
 * H = (3 me/mh) * ne * kB * (nu_ei + nu_en)
 * Q_eh = H * (Te - Th)
 */
static real nl_exchange_H(real Te, real ne)
{
    real Te_eV = Te * NL_K_TO_EV;    /* eV (E10 修复: 原为 Te*ECHARGE/KB, 量纲倒置) */
    real lnL;
    real nu_ei, nu_en, vth, n_gas, H;

    if (Te_eV < 1e-6) Te_eV = 1e-6;
    lnL = nl_coulomb_lnL(ne, Te_eV);

    /* NRL: nu_ei momentum [1/s], ne in cm^-3, Z=1 */
    nu_ei = 2.91e-6 * (ne * 1.0e-6) * lnL / pow(Te_eV, 1.5);

    /* e-neutral: nu_en = n_gas * sigma_en * v_th */
    n_gas = nl_p_gas / (NL_KB * ((Te > 200.0) ? Te : 200.0));
    vth = sqrt(8.0 * NL_KB * Te / (3.141592653589793 * NL_ME));
    nu_en = n_gas * nl_sigma_en * vth;

    /* 每次碰撞能量交换分数 3me/mh（与 tau_eh 分析一致） */
    H = (3.0 * NL_ME / NL_MHEAVY) * ne * NL_KB * (nu_ei + nu_en);
    return H * nl_exchange_scale;
}

/* ---------------- 工具：电子有效热导 [W/(m K)] ----------------
 * 【简化】自由电子动理论 k_e = (5/2) * ne * kB * (kB Te/me) * tau_e
 * tau_e = 1/(nu_ei+nu_en)，再乘可调因子做敏感性。
 */
static real nl_electron_k(real Te, real ne)
{
    real Te_eV = Te * NL_K_TO_EV;    /* eV (E10 修复) */
    real lnL, nu_ei, nu_en, vth, n_gas, tau_e, ke;
    if (Te_eV < 1e-6) Te_eV = 1e-6;
    lnL = nl_coulomb_lnL(ne, Te_eV);
    nu_ei = 2.91e-6 * (ne * 1.0e-6) * lnL / pow(Te_eV, 1.5);
    n_gas = nl_p_gas / (NL_KB * ((Te > 200.0) ? Te : 200.0));
    vth = sqrt(8.0 * NL_KB * Te / (3.141592653589793 * NL_ME));
    nu_en = n_gas * nl_sigma_en * vth;
    tau_e = 1.0 / ((nu_ei + nu_en) > 1e-30 ? (nu_ei + nu_en) : 1e-30);
    ke = 2.5 * ne * NL_KB * (NL_KB * Te / NL_ME) * tau_e;
    /* 限幅：防止低温 ne 极小时 ke 数值异常 */
    if (ke < 1e-4) ke = 1e-4;
    if (ke > 1.0e6) ke = 1.0e6;
    return ke * nl_k_e_factor;
}

/* ============================================================================
 * 供 main UDF 调用的公共入口（extern）
 * ============================================================================ */

/* 返回当前单元电子温度（UDM21 伪时间载体），带 clamp。
 * 实现调整：UDS 挂载在本环境受限，改用 UDM21 存 Te；
 * 初值为 0 时（未初始化）自动回落到 Th，保证连续启动。 */
real nl_get_Te(cell_t c, Thread *t)
{
    real Te;
    if (!nl_two_t_enable) return C_T(c, t);
    if (nl_uds_solver_mode)
        Te = C_UDSI(c, t, 2);                                /* 真PDE: Te 由 UDS2 求解器给出 */
    else
        Te = C_UDMI(c, t, 21);                               /* 第一版: UDM21 伪时间载体 */
    if (!(Te > nl_te_min) || Te > nl_te_max || Te != Te)     /* NaN/未初始化检查 */
        Te = C_T(c, t);                                      /* 回落到 Th */
    return Te;
}

/* 真PDE模式查询（供 main UDF 决定是否跳过 ADJUST 伪时间推进） */
int nl_uds_mode(void) { nl_load_config(); return nl_uds_solver_mode; }

/* 把求解后的 Te 镜像到 UDM21 供监测/电导率 hook 之外的诊断使用 */
void nl_mirror_te_to_udm(cell_t c, Thread *t, real Te) { C_UDMI(c, t, 21) = Te; }

/* 计算 ne，返回 ne（不存 UDM，避免越界；原 case 仅 23 个 UDM：0..22） */
real nl_update_ne(cell_t c, Thread *t, real Te)
{
    real ne;
    if (nl_ne_mode == 0)
        ne = nl_saha_ne(Te);
    else
    {
        /* 模式1：由 UDM0 (sigma) 反推 ne（sigma = ne e^2/(me nu_en)） */
        real sig = C_UDMI(c, t, 0);
        real n_gas = nl_p_gas / (NL_KB * ((Te > 200.0) ? Te : 200.0));
        real vth = sqrt(8.0 * NL_KB * Te / (3.141592653589793 * NL_ME));
        real nu_en = n_gas * nl_sigma_en * vth;
        if (sig > 1e-12 && nu_en > 1e-30)
            ne = sig * NL_ME * nu_en / (NL_ECHARGE * NL_ECHARGE);
        else
            ne = nl_saha_ne(Te);
    }
    return ne;
}

/* 计算 Q_eh 并写入 UDM22，返回 Q_eh [W/m3]（UDM21=Te, UDM22=Qeh） */
real nl_update_exchange(cell_t c, Thread *t, real Te, real Th, real ne)
{
    real H = nl_exchange_H(Te, ne);
    real Q = H * (Te - Th);
    C_UDMI(c, t, 22) = Q;
    return Q;
}

/* 交换系数 H [W/(m3 K)]（供源项 dS 线性化现算，不存 UDM） */
real nl_exchange_H_public(real Te, real ne) { return nl_exchange_H(Te, ne); }

/* 电子热导（供 diffusivity 用） */
real nl_electron_k_cell(cell_t c, Thread *t)
{
    real Te = nl_get_Te(c, t);
    real ne = nl_update_ne(c, t, Te);
    return nl_electron_k(Te, ne);
}

/* ---------------------------------------------------------------------------
 * v2.1: 电子热输运（面邻居扩散）∇·(k_e ∇Te) 的离散系数 [W/(m^3 K)]。
 *
 * 【E10 修复 2026-11-23】拆成 Dsum(对角) 与 Dsrc(邻居源) 两项：
 *   ∇·(k∇Te) ≈ Dsrc - Dsum*Te_c,
 *   Dsum = Σ coef_j,  Dsrc = Σ coef_j*Te_nb,  coef_j = kface*A/(dist*V).
 * 把 -Dsum*Te_c 的对角项放进推进分母，使扩散无条件稳定
 * （核心区 k_e≈130, 显式扩散数 w*Dsum/C≈50≫1，必须隐式化）。
 * 稳态方程 ∇·(k∇Te)+qJ-Qeh=0 保持不变。
 * 严格保护：边界跳过、NaN 检查、零距离/零面积/异常邻居跳过。
 * --------------------------------------------------------------------------- */
static void nl_diffusion_terms(cell_t c, Thread *t, real Te_c,
                               real *Dsum_out, real *Dsrc_out)
{
    *Dsum_out = 0.0;
    *Dsrc_out = 0.0;
#if !RP_HOST
    {
        int i, nf;
        real xc[ND_ND], xn[ND_ND], area[ND_ND], amag, dist;
        real ke_c = nl_electron_k_cell(c, t);
        real vol = C_VOLUME(c, t);
        real Dsum = 0.0, Dsrc = 0.0;

        if (!(vol > 1e-20) || vol != vol) return;
        C_CENTROID(xc, c, t);

        nf = C_NFACES(c, t);
        for (i = 0; i < nf; ++i)
        {
            face_t f = C_FACE(c, t, i);
            Thread *ft = C_FACE_THREAD(c, t, i);
            cell_t c0, c1, cn;
            Thread *tn;
            real Te_nb, kface, coef;

            if (ft == NULL || BOUNDARY_FACE_THREAD_P(ft)) continue;
            c0 = F_C0(f, ft);
            c1 = F_C1(f, ft);
            if      (c0 == c) { cn = c1; tn = THREAD_T1(ft); }
            else if (c1 == c) { cn = c0; tn = THREAD_T0(ft); }
            else continue;
            if (tn == NULL) continue;

            Te_nb = C_UDMI(cn, tn, 21);
            if (!(Te_nb > 1.0) || Te_nb > 1e6 || Te_nb != Te_nb) continue;

            C_CENTROID(xn, cn, tn);
            {
                real dx = 0.0;
                int k;
                for (k = 0; k < ND_ND; ++k) dx += (xc[k]-xn[k])*(xc[k]-xn[k]);
                dist = sqrt(dx);
            }
            if (!(dist > 1e-12)) continue;

            F_AREA(area, f, ft);
            {
                real a2 = 0.0;
                int k;
                for (k = 0; k < ND_ND; ++k) a2 += area[k]*area[k];
                amag = sqrt(a2);
            }
            if (!(amag > 1e-14)) continue;

            kface = 0.5 * (ke_c + nl_electron_k(Te_nb, nl_saha_ne(Te_nb)));
            coef  = kface * amag / (dist * vol);
            if (!(coef > 0.0) || coef != coef || coef > 1.0e12) continue;
            Dsum += coef;
            Dsrc += coef * Te_nb;
        }
        *Dsum_out = Dsum;
        *Dsrc_out = Dsrc;
    }
#else
    (void)c; (void)t; (void)Te_c;
#endif
}

/* ---------------------------------------------------------------------------
 * 电子温度显式推进（伪时间松弛），在 ADJUST 中每迭代调用一次。
 *
 * 局域能量平衡（第一版，无空间扩散）：
 *   Te^{n+1} = Te^n + omega * ( q_J - Q_eh ) / C_num
 * 稳态解满足 q_J = Q_eh（物理正确，与 C_num 无关）；
 * C_num 只是数值伪热容，控制收敛速度。稳定条件 omega*H/C_num < 1。
 *
 * 【局限】第一版未含电子空间热输运 ∇·(k_e∇Te)。因电子-重粒子耦合极快
 * (tau~1e-7s)、Te 场紧贴 Th，忽略扩散对稳态温差影响有限；
 * 但严格 2T 应包括该项，列为 v2 待办（见设计文档 2.7）。
 * --------------------------------------------------------------------------- */
static real nl_C_num   = 1.0e6;   /* 伪热容 [J/(m3 K)]（数值用途，仅控收敛速度） */
static real nl_omega   = 0.50;    /* 松弛因子 */
void nl_advance_te_field(Domain *d)
{
#if !RP_HOST
    Thread *t;
    cell_t c;
    if (!nl_two_t_enable) return;
    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            real Te, Th, qJ, ne, H, a, Te_new;
            real Dsum = 0.0, Dsrc = 0.0;

            /* 【E13 修复 2026-11-24】真PDE模式：ADJUST 在 initialize-flow 阶段
             * 就会被调用，此时 UDS2 存储可能尚未分配，直接读 C_UDSI(c,t,2) 会
             * SIGSEGV（与 E05 的 C_UDSI_G 野指针同类）。因此 ADJUST 在 UDS 模式
             * 下完全不读 UDS2、不推进 Te；Te 由 Fluent UDS 求解器推进，
             * Qeh/UDM22 由 source_electron_energy 在迭代中更新。 */
            if (nl_uds_solver_mode)
                continue;

            Te = nl_get_Te(c, t);
            Th = C_T(c, t);
            qJ = C_UDMI(c, t, 20);             /* 焦耳热沉积到电子 */
            ne = nl_update_ne(c, t, Te);
            H  = nl_exchange_H(Te, ne);        /* 交换系数 [W/(m3 K)] */
            if (nl_diff_enable)
                nl_diffusion_terms(c, t, Te, &Dsum, &Dsrc);  /* 电子热输运系数 */

            /* 半隐式推进（对交换项 + 扩散对角项隐式，无条件稳定）：
             * C/w*(Te^{n+1}-Te^n) = qJ + (Dsrc - Dsum*Te^{n+1}) - H*(Te^{n+1}-Th)
             * 稳态解 div(k_e grad Te) + qJ - H(Te-Th) = 0 与 C、w 无关。 */
            a = nl_omega * (H + Dsum) / nl_C_num;
            Te_new = (Te + nl_omega * (qJ + Dsrc + H * Th) / nl_C_num) / (1.0 + a);
            if (!(Te_new > nl_te_min) || Te_new > nl_te_max || Te_new != Te_new)
                Te_new = Th;                   /* 异常保护 */

            C_UDMI(c, t, 21) = Te_new;         /* Te */
            C_UDMI(c, t, 22) = H * (Te_new - Th); /* Qeh 用新 Te 更新，供 energy_Joule 读取 */
        }
        end_c_loop(c, t)
    }
#endif
}

/* 配置加载入口（ADJUST 中调用一次） */
void nl_ensure_config(void) { nl_load_config(); }

/* 是否启用 2T */
int nl_is_enabled(void) { nl_load_config(); return nl_two_t_enable; }

/* 电子能量损失占比（辐射等），供源项 UDF 使用 */
real nl_q_loss_frac_value(void) { nl_load_config(); return nl_q_loss_frac; }
