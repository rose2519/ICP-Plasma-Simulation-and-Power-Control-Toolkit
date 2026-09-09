#include "udf.h"
#include <math.h>
#include <stdio.h>

/* Electrical conductivity supplied by air_property_0_1atm.c */
extern real air_electrical_conductivity_0_1atm(real temp);

/* ============================================================
   2026-09-10  SMOOTH SEED-TO-TABLE TRANSITION  (no iteration
   counter, no "switch-off" step - pure function of T)
   ------------------------------------------------------------
   Axial core (r < 0.0375 m):
     T <= T_BLEND_LO            -> SIGMA_SEED (150 S/m plateau)
     T_BLEND_LO < T < T_BLEND_HI -> linear blend between seed and
                                    the real 0.1 atm table value:
       w      = (T - T_BLEND_LO)/(T_BLEND_HI - T_BLEND_LO)
       sigma  = (1-w)*SIGMA_SEED + w*sigma_table(T)
     T >= T_BLEND_HI            -> pure 0.1 atm table lookup

   Bulk (r >= 0.0375 m): pure 0.1 atm table lookup (unchanged).

   Because the seed is a continuous function of temperature there
   is NO abrupt removal step: the conducting path can never
   collapse to zero in one iteration (previously power dropped
   to ~0 the moment the seed was switched off).

   Nothing else in the model is touched.

   Tuning: SIGMA_SEED / T_BLEND_LO / T_BLEND_HI (macros below)
   ============================================================ */
#define SIGMA_SEED  150.0    /* seed conductivity [S/m]        */
#define T_BLEND_LO  5000.0   /* T <= this -> sigma = SIGMA_SEED */
#define T_BLEND_HI  8000.0   /* T >= this -> pure table lookup */

DEFINE_ADJUST(my_adjust, d)//
{

	real PI = 3.14159;
	real f = 1.7e6;//
	real OMIGA = 10.68e6;//

	Thread* t;
	cell_t c;
	thread_loop_c(t, d)
	{
		begin_c_loop(c, t)
		{
			real xc[ND_ND];
			C_CENTROID(xc, c, t);
			real temp = C_T(c, t);

			real x = xc[0];
			real r = xc[1];
			if (r < 1e-10) r = 1e-10; /* keep a/r, a/r^2 finite near axis */
			//UDM0: electrical conductivity.
			//  Centerline ignition zone (r < 0.0375 m):
			//    T <= 5000 K            -> 150 S/m (seed plateau)
			//    5000 K < T < 8000 K    -> smooth blend:
			//        w = (T-5000)/3000,  sigma = (1-w)*150 + w*sigma_table(T)
			//    T >= 8000 K            -> pure 0.1 atm table lookup
			//  Bulk (r >= 0.0375 m): pure 0.1 atm table lookup, unchanged.
			if (r < 0.0375)
			{
				if (temp <= T_BLEND_LO)
					C_UDMI(c, t, 0) = SIGMA_SEED;
				else if (temp >= T_BLEND_HI)
					C_UDMI(c, t, 0) = air_electrical_conductivity_0_1atm(temp);
				else
				{
					real w = (temp - T_BLEND_LO) / (T_BLEND_HI - T_BLEND_LO);
					C_UDMI(c, t, 0) = (1.0 - w) * SIGMA_SEED
						+ w * air_electrical_conductivity_0_1atm(temp);
				}
			}
			else
				C_UDMI(c, t, 0) = air_electrical_conductivity_0_1atm(temp);

			/***********************************************/
			C_UDMI(c, t, 1) = C_UDSI_G(c, t, 0)[0]; //ax
			C_UDMI(c, t, 2) = C_UDSI_G(c, t, 0)[1]; //ay
			C_UDMI(c, t, 3) = C_UDSI_G(c, t, 1)[0]; //bx
			C_UDMI(c, t, 4) = C_UDSI_G(c, t, 1)[1]; //by
			/***********************************************/

			C_UDMI(c, t, 6) = C_UDSI(c, t, 0) * C_UDSI(c, t, 0) + C_UDSI(c, t, 1) * C_UDSI(c, t, 1);//a+b

			//
			C_UDMI(c, t, 7) = 0.5 * C_UDMI(c, t, 0) * OMIGA * OMIGA * C_UDMI(c, t, 6);//

			//
			C_UDMI(c, t, 8) = -0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[1] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[1]);//Fr
			C_UDMI(c, t, 9) = -0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[0] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[0]);//Fz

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


		}
		end_c_loop(c, t)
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
	real Ic =350;//A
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
DEFINE_SOURCE(energy_Joule, c, t, dS, eqn)//
{
	real source;
	real T = C_T(c, t);
	real xc[ND_ND];
	C_CENTROID(xc, c, t);
	source = C_UDMI(c, t, 7);
	dS[eqn] = 0.0;
	return source;
}








