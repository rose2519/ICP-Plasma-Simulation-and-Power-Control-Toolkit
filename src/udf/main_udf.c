#include "udf.h"
#include <math.h>
#include <stdio.h>

/* CRITICAL: prototype of the cross-file conductivity function.
   Without this declaration C assumes "int f()" and the returned
   double is truncated to garbage (the caller reads EAX, not XMM0).
   Symptom: sigma_real reports the array index instead of S/m. */
extern real air_electrical_conductivity_0_1atm(real temp);

/* ============================================================
   Fixed-power + seed-to-real-conductivity version (2026-09-10)

   [1] Fixed deposited power:
       P_dep = 30 kW = 90 kW panel power * 1/3 thermal efficiency.
       The total scaled Joule heat in the plasma zone is controlled
       to P_dep every ADJUST call.

   [2] Startup conductivity seed:
       sigma_seed = 150 S/m is retained during plasma ignition.

   [3] Self-sustain detection:
       The seed is NOT removed merely because one cell reaches 6000 K.
       The plasma must satisfy a stability criterion for several
       consecutive ADJUST calls.

   [4] Smooth seed removal:
       After self-sustain is detected, sigma is transitioned from
       150 S/m to the real temperature-dependent table value over
       TRANSITION_CALLS ADJUST calls.
       After the transition, sigma = sigma_real(T) permanently.

   [5] Initial power overshoot protection:
       On the first valid ADJUST call, the scale factor is initialized
       directly from P_dep / S_raw instead of starting from c = 1.
       Subsequent updates use relaxation.

   [6] Diagnostics:
       Console prints lambda-free seed state, Tmax, Tavg, sigma range,
       S_raw, scale_c and actual scaled power.

   IMPORTANT:
       This version does NOT use lambda and does NOT change coil current.
       Ic = 350 A remains fixed.
       The existing UDS equations, Lorentz-force formulation and
       air_electrical_conductivity_0_1atm() interface are preserved.

   UDM:
       UDM0  = effective conductivity
       UDM7  = raw Joule heat
       UDM8/9 = scaled Lorentz force
       UDM20 = scaled Joule heat used by energy source
   ============================================================ */

#define SIGMA_SEED       150.0       /* startup conductivity [S/m] */
#define SIGMA_FLOOR      1.0         /* conductivity floor [S/m] */

#define P_PANEL          90000.0     /* panel input power [W] */
#define THERMAL_EFF      (1.0/3.0)   /* thermal efficiency */
#define P_TARGET          (P_PANEL * THERMAL_EFF) /* 30 kW */

#define C_RELAX          0.5         /* scale-factor relaxation */

/* Self-sustain criterion */
#define T_SELF_SUSTAIN   6000.0      /* candidate sustain temperature [K] */
#define HOT_VOL_FRAC     0.15        /* required hot-volume fraction of the plasma zone */
#define STABLE_CALLS     30          /* consecutive stable ADJUST calls */
#define STABLE_REL_TOL   0.01        /* 1% relative Tmax variation */

/* Smooth seed removal */
#define TRANSITION_CALLS 400         /* ADJUST calls for seed -> real sigma */

#define ZONE_PLASMA      23          /* plasma fluid-zone ID */

static real g_scale_c = 1.0;
static real g_power_S = 0.0;

static int  g_initialized = 0;
static int  g_self_sustain = 0;
static int  g_transition_active = 0;
static int  g_transition_count = 0;
static int  g_stable_count = 0;
static real g_prev_tmax = 0.0;

/* Returns seed blending factor:
      1.0 = pure 150 S/m seed
      0.0 = pure real sigma(T)
*/
static real seed_weight(void)
{
    real w = 1.0;

    if (g_transition_active)
    {
        w = 1.0 - ((real)g_transition_count / (real)TRANSITION_CALLS);
        if (w < 0.0) w = 0.0;
    }
    else if (g_self_sustain)
    {
        w = 0.0;
    }

    return w;
}

/* ============================================================
   Main electromagnetic / power-control ADJUST
   ============================================================ */
DEFINE_ADJUST(my_adjust, d)
{
    real OMIGA = 10.68e6;

    Thread* t;
    cell_t c;

    real S_local = 0.0;
    real V_local = 0.0;
    real Vhot_local = 0.0;
    real Tsum_local = 0.0;
    real Tmax_local = -1.0e30;
    real sigma_real_min_local = 1.0e30;
    real sigma_real_max_local = -1.0e30;
    real sigma_eff_min_local = 1.0e30;
    real sigma_eff_max_local = -1.0e30;

    real w_seed;
    real Tavg;
    real Tmax;
    real Vhot;
    real hot_frac;
    real sigma_real_min;
    real sigma_real_max;
    real sigma_eff_min;
    real sigma_eff_max;
    real P_actual_local;
    real P_actual;
    real rel_tchange = 0.0;

    /*
       During transition, advance the seed-removal weight after each
       ADJUST.  The current call uses the current weight, so the
       transition is smooth rather than an instantaneous switch.
    */
    w_seed = seed_weight();

    /* ------------------------------------------------------------
       PASS 1:
       Calculate conductivity, fields and RAW Joule heat.
       Also integrate raw Joule heat over the plasma zone.
       ------------------------------------------------------------ */
    thread_loop_c(t, d)
    {
        int is_plasma = (THREAD_ID(t) == ZONE_PLASMA);

        begin_c_loop(c, t)
        {
            real xc[ND_ND];
            real temp;
            real r;
            real s_real;
            real s_eff;
            real q_raw;

            C_CENTROID(xc, c, t);
            temp = C_T(c, t);

            r = xc[1];
            if (r < 1.0e-10)
                r = 1.0e-10;

            /* Real temperature-dependent conductivity from existing
               property UDF. */
            s_real = air_electrical_conductivity_0_1atm(temp);
            if (s_real < SIGMA_FLOOR)
                s_real = SIGMA_FLOOR;

            /*
               Geometric blending is used ONLY as a numerical seed-removal
               path.  Final state is exactly s_real.
            */
            /* Geometric (log-space) blending: sigma spans 3-4 decades,
               so log-sigma varies linearly and the skin depth
               delta ~ sigma^(-1/2) shrinks at a uniform rate. */
            s_eff = pow(SIGMA_SEED, w_seed) * pow(s_real, 1.0 - w_seed);
            if (s_eff < SIGMA_FLOOR)
                s_eff = SIGMA_FLOOR;

            C_UDMI(c, t, 0) = s_eff;

            if (is_plasma)
            {
                if (s_real < sigma_real_min_local)
                    sigma_real_min_local = s_real;
                if (s_real > sigma_real_max_local)
                    sigma_real_max_local = s_real;
                if (s_eff < sigma_eff_min_local)
                    sigma_eff_min_local = s_eff;
                if (s_eff > sigma_eff_max_local)
                    sigma_eff_max_local = s_eff;

                if (temp > Tmax_local)
                    Tmax_local = temp;

                V_local += C_VOLUME(c, t);
                Tsum_local += temp * C_VOLUME(c, t);

                if (temp >= T_SELF_SUSTAIN)
                    Vhot_local += C_VOLUME(c, t);
            }

            C_UDMI(c, t, 1) = C_UDSI_G(c, t, 0)[0];
            C_UDMI(c, t, 2) = C_UDSI_G(c, t, 0)[1];
            C_UDMI(c, t, 3) = C_UDSI_G(c, t, 1)[0];
            C_UDMI(c, t, 4) = C_UDSI_G(c, t, 1)[1];

            C_UDMI(c, t, 6) =
                C_UDSI(c, t, 0) * C_UDSI(c, t, 0) +
                C_UDSI(c, t, 1) * C_UDSI(c, t, 1);

            /* Raw Joule heat */
            q_raw = 0.5 * C_UDMI(c, t, 0) *
                    OMIGA * OMIGA * C_UDMI(c, t, 6);

            C_UDMI(c, t, 7) = q_raw;

            if (is_plasma)
                S_local += q_raw * C_VOLUME(c, t);

            C_UDMI(c, t, 10) = C_UDSI(c, t, 0) / (r*r);
            C_UDMI(c, t, 11) = C_UDSI(c, t, 1) / (r*r);

            C_UDMI(c, t, 12) = OMIGA * C_UDSI(c, t, 1);
            C_UDMI(c, t, 13) = -OMIGA * C_UDSI(c, t, 0);

            C_UDMI(c, t, 14) = C_UDMI(c, t, 0) * C_UDMI(c, t, 12);
            C_UDMI(c, t, 15) = C_UDMI(c, t, 0) * C_UDMI(c, t, 13);

            C_UDMI(c, t, 16) =
                C_UDSI(c, t, 0) / r + C_UDSI_G(c, t, 0)[1];
            C_UDMI(c, t, 17) =
                C_UDSI(c, t, 1) / r + C_UDSI_G(c, t, 1)[1];

            C_UDMI(c, t, 18) = -C_UDSI_G(c, t, 0)[0];
            C_UDMI(c, t, 19) = -C_UDSI_G(c, t, 1)[0];
        }
        end_c_loop(c, t)
    }

    /* Parallel-safe global diagnostics */
    g_power_S = PRF_GRSUM1(S_local);

    V_local = PRF_GRSUM1(V_local);
    Vhot = PRF_GRSUM1(Vhot_local);
    Tsum_local = PRF_GRSUM1(Tsum_local);
    Tmax = PRF_GRHIGH1(Tmax_local);
    sigma_real_min = PRF_GRLOW1(sigma_real_min_local);
    sigma_real_max = PRF_GRHIGH1(sigma_real_max_local);
    sigma_eff_min = PRF_GRLOW1(sigma_eff_min_local);
    sigma_eff_max = PRF_GRHIGH1(sigma_eff_max_local);

    if (V_local > 1.0e-30)
        Tavg = Tsum_local / V_local;
    else
        Tavg = 0.0;

    if (V_local > 1.0e-30)
        hot_frac = Vhot / V_local;
    else
        hot_frac = 0.0;

    /*
       ------------------------------------------------------------
       SELF-SUSTAIN DETECTION

       We require BOTH:
         (a) Tmax >= 6000 K, and
         (b) the hot volume (T >= 6000 K) occupying at least
             HOT_VOL_FRAC of the plasma zone,
       plus small Tmax variation for STABLE_CALLS consecutive calls.

       A single hot cell therefore cannot remove the seed, which would
       otherwise quench the discharge when the cold regions lose their
       seed conductivity.
       ------------------------------------------------------------
    */
    if (!g_self_sustain && !g_transition_active)
    {
        if (Tmax >= T_SELF_SUSTAIN && hot_frac >= HOT_VOL_FRAC)
        {
            if (g_prev_tmax > 1.0)
            {
                rel_tchange = fabs(Tmax - g_prev_tmax) / g_prev_tmax;
            }

            if (g_prev_tmax > 1.0 && rel_tchange <= STABLE_REL_TOL)
                g_stable_count++;
            else
                g_stable_count = 0;

            if (g_stable_count >= STABLE_CALLS)
            {
                g_self_sustain = 1;
                g_transition_active = 1;
                g_transition_count = 0;
                g_stable_count = 0;

                if (I_AM_NODE_ZERO_P)
                    printf("\n[ICP] SELF-SUSTAIN DETECTED: Tmax=%.1f K, Tavg=%.1f K\n"
                           "[ICP] Starting smooth conductivity seed removal: %d calls\n\n",
                           Tmax, Tavg, TRANSITION_CALLS);
            }
        }
        else
        {
            g_stable_count = 0;
        }
    }

    g_prev_tmax = Tmax;

    /*
       ------------------------------------------------------------
       POWER CONTROL

       First valid call: initialize c directly to P_TARGET/S_raw.
       This removes the c=1 initial overshoot.

       Later calls: relaxed update.
       ------------------------------------------------------------
    */
    if (g_power_S > 1.0e-20)
    {
        real c_new = P_TARGET / g_power_S;

        if (!g_initialized)
        {
            g_scale_c = c_new;
            g_initialized = 1;
        }
        else if (c_new < g_scale_c)
        {
            /*
               S_raw grew, so the gain must be cut IMMEDIATELY.
               With symmetric relaxation the A field builds up far
               faster than c can decay, and P_actual = c * S_raw
               overshoots P_target by orders of magnitude (observed:
               5.9e6 W against a 3.0e4 W target at start-up).
               Downward: no relaxation.  Upward: relaxed.
            */
            g_scale_c = c_new;
        }
        else
        {
            g_scale_c =
                C_RELAX * c_new +
                (1.0 - C_RELAX) * g_scale_c;
        }
    }

    /*
       ------------------------------------------------------------
       PASS 2:
       Apply the CURRENT scale factor to Joule heat and Lorentz force.
       This removes the old one-iteration lag.
       ------------------------------------------------------------ */
    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            C_UDMI(c, t, 8) =
                g_scale_c *
                (-0.5 * OMIGA * C_UDMI(c, t, 0) *
                 (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[1] -
                  C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[1]));

            C_UDMI(c, t, 9) =
                g_scale_c *
                (-0.5 * OMIGA * C_UDMI(c, t, 0) *
                 (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[0] -
                  C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[0]));

            C_UDMI(c, t, 20) =
                g_scale_c * C_UDMI(c, t, 7);
        }
        end_c_loop(c, t)
    }

    /* Actual scaled power diagnostic */
    P_actual_local = 0.0;

    thread_loop_c(t, d)
    {
        if (THREAD_ID(t) == ZONE_PLASMA)
        {
            begin_c_loop(c, t)
            {
                P_actual_local +=
                    C_UDMI(c, t, 20) * C_VOLUME(c, t);
            }
            end_c_loop(c, t)
        }
    }

    P_actual = PRF_GRSUM1(P_actual_local);

    /*
       Advance seed-removal transition AFTER the current call.
       At the end of the last transition call, switch permanently
       to the real conductivity.
    */
    if (g_transition_active)
    {
        g_transition_count++;

        if (g_transition_count >= TRANSITION_CALLS)
        {
            g_transition_active = 0;
            g_self_sustain = 1;

            if (I_AM_NODE_ZERO_P)
                printf("\n[ICP] CONDUCTIVITY SEED REMOVED.\n"
                       "[ICP] Final model: sigma = sigma_real(T)\n\n");
        }
    }

    /* Console diagnostics */
    {
        static int ncall = 0;

        if (ncall++ % 10 == 0)
        {
            const char* state;

            if (g_transition_active)
                state = "TRANSITION";
            else if (g_self_sustain)
                state = "REAL_SIGMA";
            else
                state = "SEED";

            if (I_AM_NODE_ZERO_P)
                printf("[ICP] state=%s  seed_w=%.3f  Tmax=%.1f K  Tavg=%.1f K  hot_frac=%.3f  "
                       "sigma_real=[%.3g, %.3g]  sigma_eff=[%.3g, %.3g]  "
                       "P_target=%.1f W  S_raw=%.3g W  scale_c=%.5g  P_actual=%.3g W\n",
                       state, w_seed, Tmax, Tavg, hot_frac,
                       sigma_real_min, sigma_real_max,
                       sigma_eff_min, sigma_eff_max,
                       P_TARGET, g_power_S, g_scale_c, P_actual);
        }
    }
}

/***********************************************/

//uds0uds1
//

DEFINE_SOURCE(source_uds0_coil, c, t, dS, eqn)//uds0
{
	real source ;
	real PI = 3.1415926;
	real OMIGA = 10.68e6;//
	real miu = 1.2567e-6;//
	real R = 0.004;//m
	real Ic =350;//A (only sets the field scale; deposited power is clamped to P_target)
	real Jc = Ic/(PI*R*R);//
	real xc[ND_ND];
	C_CENTROID(xc, c, t);

	source = miu * Jc - C_UDMI(c, t, 10);
	dS[eqn] = 0.0;
	return source;
}

/***********************************************/
DEFINE_SOURCE(source_uds1_coil, c, t, dS, eqn)//uds1
{
	real source;
	source = -C_UDMI(c, t, 11);
	dS[eqn] = 0.0;
	return source;
}
/***********************************************/
DEFINE_SOURCE(source_uds0_plasma, c, t, dS, eqn)//uds0
{
	real source;
	real miu = 1.2567e-6;//
	real OMIGA = 10.68e6;//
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
DEFINE_SOURCE(source_uds1_plasma, c, t, dS, eqn)//uds1
{
	real source;
	real miu = 1.2567e-6;//
	real OMIGA =10.68e6;//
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
DEFINE_SOURCE(source_uds0_air, c, t, dS, eqn)//uds0
{
	real source;
	source = -C_UDMI(c, t, 10);
	dS[eqn] = 0.0;
	return source;
}
/***********************************************/
DEFINE_SOURCE(source_uds1_air, c, t, dS, eqn)//uds1
{
	real source;
	source = -C_UDMI(c, t, 11);
	dS[eqn] = 0.0;
	return source;
}
/***********************************************/

DEFINE_SOURCE(z_potential_Vector, c, t, dS, eqn)//,
{
	real source;
	source = C_UDMI(c, t, 9);
	dS[eqn] = 0.0;
	return source;
}
/************************************************/
DEFINE_SOURCE(r_potential_Vector, c, t, dS, eqn)//
{
	real source;
	source = C_UDMI(c, t, 8);
	dS[eqn] = 0.0;
	return source;
}
/************************************************/
/* Energy-equation Joule source: reads UDM20 (already scaled to P_target),
   no longer the raw UDM7 */
DEFINE_SOURCE(energy_Joule, c, t, dS, eqn)//
{
	real source;
	real T = C_T(c, t);
	real xc[ND_ND];
	C_CENTROID(xc, c, t);
	source = C_UDMI(c, t, 20);
	dS[eqn] = 0.0;
	return source;
}
