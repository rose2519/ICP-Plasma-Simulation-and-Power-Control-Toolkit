#include "udf.h"
#include <math.h>
#include <stdio.h>

/* Electrical conductivity supplied by air_property_0_1atm.c */
extern real air_electrical_conductivity_0_1atm(real temp);

/* ============================================================
   Continuation + fixed-power version (2026-09-10).
   Changes vs. the 09-08 seed version:
   [1] Conductivity: hard 5000 K switch -> lambda continuation
       sigma_eff = SIGMA_SEED^(1-lam) * sigma_real(T)^lam, floored at 1.
       lam=0: uniform 150 S/m seed field (old "seed state")
       lam=1: fully real table lookup (true physics)
   [2] Fixed current -> fixed power (renormalization):
       each ADJUST integrates raw Joule heat S over the plasma zone,
       scale factor c = P_target / S (relaxed 0.5), and both the Joule
       heat (UDM20) and the Lorentz force (UDM8/9) are multiplied by c.
       c is updated one iteration late (lagged) to kill positive feedback.
   [3] P_target ramps linearly with lambda:
       P = P_MIN + (P_FULL - P_MIN)*lam   (2 kW -> 23.3 kW)

   lambda is read from the file "icp_lambda.txt" in the Fluent working
   directory (one number per file). Edit the file to advance lambda.
   If the file is missing, lam = 0.0 (safest seed state).

   IMPORTANT: Fluent UDM count must be set to 21 (UDM0 .. UDM20).
   ============================================================ */

#define SIGMA_SEED   150.0   /* seed conductivity at lam=0 [S/m] */
#define SIGMA_FLOOR  1.0     /* conductivity floor [S/m] */
#define P_FULL       23300.0 /* target deposited power [W] = 70 kW x 1/3 */
#define P_MIN        2000.0  /* starting deposited power at lam=0 [W] */
#define C_RELAX      0.5     /* relaxation factor for the power scale c */
#define ZONE_PLASMA  23      /* plasma fluid-zone ID (verified in cas) */

static real g_scale_c = 1.0; /* power scale factor (lagged one iter) */
static real g_power_S = 0.0; /* raw integrated Joule heat [W] (diagnostic) */

/* Read lambda from icp_lambda.txt; fall back to 0.0 if unreadable. */
static real icp_lambda(void)
{
	FILE* fp;
	real lam = 0.0;
	fp = fopen("icp_lambda.txt", "r");
	if (fp != NULL)
	{
		if (fscanf(fp, "%lf", &lam) != 1)
			lam = 0.0;
		fclose(fp);
	}
	if (lam < 0.0) lam = 0.0;
	if (lam > 1.0) lam = 1.0;
	return lam;
}

DEFINE_ADJUST(my_adjust, d)
{

	real PI = 3.14159;
	real f = 1.7e6;//
	real OMIGA = 10.68e6;//

	real lam  = icp_lambda();
	real Ptgt = P_MIN + (P_FULL - P_MIN) * lam; /* current target power */
	real S_local = 0.0;

	Thread* t;
	cell_t c;
	thread_loop_c(t, d)
	{
		int is_plasma = (THREAD_ID(t) == ZONE_PLASMA);
		begin_c_loop(c, t)
		{
			real xc[ND_ND];
			C_CENTROID(xc, c, t);
			real temp = C_T(c, t);

			real x = xc[0];
			real r = xc[1];
			if (r < 1e-10) r = 1e-10; /* keep a/r, a/r^2 finite near axis */

			/* UDM0: effective electrical conductivity.
			   Geometric (log-space) interpolation between the seed value
			   and the real table value, then floored. */
			{
				real s_real = air_electrical_conductivity_0_1atm(temp);
				real s_eff;
				if (s_real < 1e-30) s_real = 1e-30;
				s_eff = pow(SIGMA_SEED, 1.0 - lam) * pow(s_real, lam);
				if (s_eff < SIGMA_FLOOR) s_eff = SIGMA_FLOOR;
				C_UDMI(c, t, 0) = s_eff;
			}

			/***********************************************/
			C_UDMI(c, t, 1) = C_UDSI_G(c, t, 0)[0]; //ax
			C_UDMI(c, t, 2) = C_UDSI_G(c, t, 0)[1]; //ay
			C_UDMI(c, t, 3) = C_UDSI_G(c, t, 1)[0]; //bx
			C_UDMI(c, t, 4) = C_UDSI_G(c, t, 1)[1]; //by
			/***********************************************/

			C_UDMI(c, t, 6) = C_UDSI(c, t, 0) * C_UDSI(c, t, 0) + C_UDSI(c, t, 1) * C_UDSI(c, t, 1);//a^2+b^2

			// raw Joule heat Q_raw = 0.5*sigma*omega^2*|A|^2 (peak convention)
			C_UDMI(c, t, 7) = 0.5 * C_UDMI(c, t, 0) * OMIGA * OMIGA * C_UDMI(c, t, 6);//

			// Lorentz force, scaled by c (same factor as Joule heat: both ~ A^2)
			C_UDMI(c, t, 8) = g_scale_c * (-0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[1] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[1]));//Fr
			C_UDMI(c, t, 9) = g_scale_c * (-0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[0] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[0]));//Fz

			//
			C_UDMI(c, t, 10) = C_UDSI(c, t, 0) / (r*r);//   a/r2
			C_UDMI(c, t, 11) = C_UDSI(c, t, 1) / (r*r);//   b/r2

			//
			C_UDMI(c, t, 12) = OMIGA * C_UDSI(c, t, 1);  // Er
			C_UDMI(c, t, 13) = -OMIGA * C_UDSI(c, t, 0); // Ei

			//
			C_UDMI(c, t, 14) = C_UDMI(c, t, 0) * C_UDMI(c, t, 12);// Jr
			C_UDMI(c, t, 15) = C_UDMI(c, t, 0) * C_UDMI(c, t, 13);// Ji

			//Bz
			C_UDMI(c, t, 16) = C_UDSI(c, t, 0) / r + C_UDSI_G(c, t, 0)[1];//
			C_UDMI(c, t, 17) = C_UDSI(c, t, 1) / r + C_UDSI_G(c, t, 1)[1];//
			//Br
			C_UDMI(c, t, 18) = -C_UDSI_G(c, t, 0)[0];//
			C_UDMI(c, t, 19) = -C_UDSI_G(c, t, 1)[0];//
			/***********************************************/

			/* UDM20: scaled Joule heat (the energy source reads this one,
			   so the volume integral equals P_target every iteration) */
			C_UDMI(c, t, 20) = g_scale_c * C_UDMI(c, t, 7);

			/* integrate raw Joule heat over the plasma zone (for next c) */
			if (is_plasma)
				S_local += C_UDMI(c, t, 7) * C_VOLUME(c, t);
		}
		end_c_loop(c, t)
	}

	/* parallel-safe global sum, then relaxed update of the scale factor */
	g_power_S = PRF_GRSUM1(S_local);
	if (g_power_S > 1e-20)
	{
		real c_new = Ptgt / g_power_S;
		g_scale_c = C_RELAX * c_new + (1.0 - C_RELAX) * g_scale_c;
	}

	/* print status every 20 iterations so lambda/power/scale can be watched */
	{
		static int ncall = 0;
		if (ncall++ % 20 == 0)
			printf("[ICP] lambda=%.3f  P_target=%.1f W  S_raw=%.2f W  scale_c=%.4g\n",
				lam, Ptgt, g_power_S, g_scale_c);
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
