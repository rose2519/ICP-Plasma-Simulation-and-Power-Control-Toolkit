#include "udf.h"
#include <math.h>
#include <stdio.h>

/* Electrical conductivity supplied by air_property_0_1atm.c */
extern real air_electrical_conductivity_0_1atm(real temp);

/* Centerline seed-conductivity scheme (2026-09-08):
   sigma is patched to 150 S/m inside the axial ignition zone
   (xc[1] < 0.0375 m) while the gas is still cold (T < 5000 K).
   This kicks off Joule heating in a wider ~37.5 mm core so the
   induced current has a usable return path, while the bulk
   (r >= 0.0375 m) stays on the 0.1 atm table and remains
   ~insulating so Joule heat concentrates inside the ignited
   core. As soon as T crosses 5000 K the lookup table takes over
   and the real plasma conductivity drives the physics. */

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
			//  - Centerline ignition zone (xc[1] < 0.0375 m, i.e. r < 0.0375):
			//      T <  5000 K -> 150 S/m (seed, starts Joule heating in
			//                     the cold axial core).
			//      T >= 5000 K -> 0.1 atm table lookup (real sigma).
			//  - Bulk (r >= 0.0375 m): pure 0.1 atm table lookup. Cold gas
			//    stays ~insulating (2e-8 S/m), so Joule heat stays
			//    concentrated inside the ignited core.
			if (r < 0.0375)
			{
				if (temp < 5000.0)
					C_UDMI(c, t, 0) = 150.0;
				else
					C_UDMI(c, t, 0) = air_electrical_conductivity_0_1atm(temp);
			}
			else
			{
				C_UDMI(c, t, 0) = air_electrical_conductivity_0_1atm(temp);
			}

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








