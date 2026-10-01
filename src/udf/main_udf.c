#include "udf.h"
#include <math.h>
#include <stdio.h>

/* Electrical conductivity supplied by air_property_0_1atm.c */
extern real air_electrical_conductivity_0_1atm(real temp);


/* ============================================================
   POWER CONTROL PARAMETERS
   ============================================================ */

#define TARGET_POWER_W       30000.0
#define INITIAL_CURRENT_A    350.0

   /* Requested control coefficient */
#define CURRENT_CHANGE_RATE  0.10

/* Current safety limits */
#define MIN_CURRENT_A        1.0
#define MAX_CURRENT_A        2000.0

/* Plasma zone */
#define PLASMA_ZONE_ID       23

/* Conductivity model */
#define SIGMA_COLD           1.0
#define SWITCH_TEMPERATURE   4550.0


/* ============================================================
   GLOBAL CURRENT
   ============================================================ */

static real coil_current = INITIAL_CURRENT_A;


/* ============================================================
   ADJUST FUNCTION
   ============================================================ */

DEFINE_ADJUST(my_adjust, d)
{
    real OMIGA = 10.68e6;

    Thread* t;
    cell_t c;

    real local_power = 0.0;
    real global_power = 0.0;

    real power_error_ratio;

    real old_current;
    real new_current;


    /* ========================================================
       PART 1
       UPDATE UDMs
       ======================================================== */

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

            if (r < 1.0e-10)
                r = 1.0e-10;


            /* =================================================
               UDM0
               ELECTRICAL CONDUCTIVITY

               T < 4550 K:
                   sigma = 1 S/m

               T >= 4550 K:
                   0.1 atm conductivity table
               ================================================= */

            if (temp < SWITCH_TEMPERATURE)
            {
                C_UDMI(c, t, 0) = SIGMA_COLD;
            }
            else
            {
                C_UDMI(c, t, 0) =
                    air_electrical_conductivity_0_1atm(temp);
            }


            /* =================================================
               UDM1 - UDM4
               VECTOR POTENTIAL GRADIENTS
               ================================================= */

            C_UDMI(c, t, 1) =
                C_UDSI_G(c, t, 0)[0];

            C_UDMI(c, t, 2) =
                C_UDSI_G(c, t, 0)[1];

            C_UDMI(c, t, 3) =
                C_UDSI_G(c, t, 1)[0];

            C_UDMI(c, t, 4) =
                C_UDSI_G(c, t, 1)[1];


            /* =================================================
               UDM5
               CURRENT
               ================================================= */

            C_UDMI(c, t, 5) = coil_current;


            /* =================================================
               UDM6
               A^2 + B^2
               ================================================= */

            C_UDMI(c, t, 6) =
                C_UDSI(c, t, 0) * C_UDSI(c, t, 0)
                +
                C_UDSI(c, t, 1) * C_UDSI(c, t, 1);


            /* =================================================
               UDM7
               JOULE HEATING
               ================================================= */

            C_UDMI(c, t, 7) =
                0.5
                * C_UDMI(c, t, 0)
                * OMIGA
                * OMIGA
                * C_UDMI(c, t, 6);


            /* =================================================
               UDM8
               LORENTZ FORCE - RADIAL
               ================================================= */

            C_UDMI(c, t, 8) =
                -0.5
                * OMIGA
                * C_UDMI(c, t, 0)
                *
                (
                    C_UDSI(c, t, 0)
                    * C_UDSI_G(c, t, 1)[1]
                    -
                    C_UDSI(c, t, 1)
                    * C_UDSI_G(c, t, 0)[1]
                    );


            /* =================================================
               UDM9
               LORENTZ FORCE - AXIAL
               ================================================= */

            C_UDMI(c, t, 9) =
                -0.5
                * OMIGA
                * C_UDMI(c, t, 0)
                *
                (
                    C_UDSI(c, t, 0)
                    * C_UDSI_G(c, t, 1)[0]
                    -
                    C_UDSI(c, t, 1)
                    * C_UDSI_G(c, t, 0)[0]
                    );


            /* =================================================
               UDM10 - UDM11
               ================================================= */

            C_UDMI(c, t, 10) =
                C_UDSI(c, t, 0) / (r * r);

            C_UDMI(c, t, 11) =
                C_UDSI(c, t, 1) / (r * r);


            /* =================================================
               UDM12 - UDM13
               ELECTRIC FIELD
               ================================================= */

            C_UDMI(c, t, 12) =
                OMIGA * C_UDSI(c, t, 1);

            C_UDMI(c, t, 13) =
                -OMIGA * C_UDSI(c, t, 0);


            /* =================================================
               UDM14 - UDM15
               CURRENT DENSITY
               ================================================= */

            C_UDMI(c, t, 14) =
                C_UDMI(c, t, 0)
                * C_UDMI(c, t, 12);

            C_UDMI(c, t, 15) =
                C_UDMI(c, t, 0)
                * C_UDMI(c, t, 13);


            /* =================================================
               UDM16 - UDM17
               Bz
               ================================================= */

            C_UDMI(c, t, 16) =
                C_UDSI(c, t, 0) / r
                +
                C_UDSI_G(c, t, 0)[1];

            C_UDMI(c, t, 17) =
                C_UDSI(c, t, 1) / r
                +
                C_UDSI_G(c, t, 1)[1];


            /* =================================================
               UDM18 - UDM19
               Br
               ================================================= */

            C_UDMI(c, t, 18) =
                -C_UDSI_G(c, t, 0)[0];

            C_UDMI(c, t, 19) =
                -C_UDSI_G(c, t, 1)[0];
        }

        end_c_loop(c, t)
    }


    /* ========================================================
       PART 2
       FIND PLASMA ZONE
       ======================================================== */

    t = Lookup_Thread(d, PLASMA_ZONE_ID);


    if (t == NULL)
    {
#if !RP_HOST

        Message(
            "\nERROR: Plasma zone %d was not found.\n",
            PLASMA_ZONE_ID
        );

#endif

        return;
    }


    /* ========================================================
       PART 3
       INTEGRATE JOULE POWER

       UDM7 = W/m^3
       C_VOLUME = cell volume
       ======================================================== */

    begin_c_loop(c, t)
    {
        local_power +=
            C_UDMI(c, t, 7)
            *
            C_VOLUME(c, t);
    }

    end_c_loop(c, t)


        /* ========================================================
           GLOBAL PARALLEL POWER
           ======================================================== */

#if !RP_HOST

        global_power =
        PRF_GRSUM1(local_power);

#endif


    /* ========================================================
       POWER VALIDITY PROTECTION
       ======================================================== */

#if !RP_HOST

    if (global_power < 0.0)
        global_power = 0.0;

#endif


    /* ========================================================
       PART 4
       CURRENT CONTROL

       Requested formula:

       I_new =
       I_old *
       [1 + 0.10 * (P_target - P_current) / P_target]
       ======================================================== */

#if !RP_HOST

    old_current = coil_current;


    power_error_ratio =
        (
            TARGET_POWER_W
            -
            global_power
            )
        /
        TARGET_POWER_W;


    /* --------------------------------------------------------
       Limit normalized power error to [-1, +1]

       This means:

       P <= 0:
           maximum +10% current change

       P = target:
           0% change

       P >= 60 kW:
           maximum -10% current change
       -------------------------------------------------------- */

    if (power_error_ratio > 1.0)
        power_error_ratio = 1.0;

    if (power_error_ratio < -1.0)
        power_error_ratio = -1.0;


    /* --------------------------------------------------------
       Main requested control law
       -------------------------------------------------------- */

    new_current =
        old_current
        *
        (
            1.0
            +
            CURRENT_CHANGE_RATE
            * power_error_ratio
            );


    /* ========================================================
       CURRENT SAFETY LIMIT
       ======================================================== */

    if (new_current > MAX_CURRENT_A)
    {
        new_current = MAX_CURRENT_A;
    }


    if (new_current < MIN_CURRENT_A)
    {
        new_current = MIN_CURRENT_A;
    }


    /* ========================================================
       UPDATE CURRENT
       ======================================================== */

    coil_current = new_current;

#endif


    /* ========================================================
       PART 5
       WRITE CURRENT INTO UDM5
       ======================================================== */

#if !RP_HOST

    thread_loop_c(t, d)
    {
        begin_c_loop(c, t)
        {
            C_UDMI(c, t, 5) = coil_current;
        }

        end_c_loop(c, t)
    }

#endif


    /* ========================================================
       PART 6
       DIAGNOSTIC OUTPUT
       ======================================================== */

#if !RP_HOST

    Message("\n");
    Message("============================================\n");
    Message("          ICP POWER CONTROL\n");
    Message("============================================\n");

    Message(
        "Old Current    = %.3f A\n",
        old_current
    );

    Message(
        "Joule Power    = %.6f kW\n",
        global_power / 1000.0
    );

    Message(
        "Target Power   = %.6f kW\n",
        TARGET_POWER_W / 1000.0
    );

    Message(
        "Power Error    = %.6f kW\n",
        (TARGET_POWER_W - global_power) / 1000.0
    );

    Message(
        "Normalized Err  = %.6f\n",
        power_error_ratio
    );

    Message(
        "Current Change = %.3f %%\n",
        100.0
        *
        (coil_current / old_current - 1.0)
    );

    Message(
        "New Current    = %.3f A\n",
        coil_current
    );

    Message(
        "UDM5 Current   = %.3f A\n",
        coil_current
    );

    Message("============================================\n");

#endif
}


/* ============================================================
   UDS0 SOURCE - COIL
   ============================================================ */

DEFINE_SOURCE(source_uds0_coil, c, t, dS, eqn)
{
    real source;

    real PI = 3.1415926;
    real miu = 1.2567e-6;

    real R = 0.004;

    real Jc;


    Jc =
        coil_current
        /
        (PI * R * R);


    source =
        miu * Jc
        -
        C_UDMI(c, t, 10);


    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   UDS1 SOURCE - COIL
   ============================================================ */

DEFINE_SOURCE(source_uds1_coil, c, t, dS, eqn)
{
    real source;


    source =
        -C_UDMI(c, t, 11);


    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   UDS0 SOURCE - PLASMA
   ============================================================ */

DEFINE_SOURCE(source_uds0_plasma, c, t, dS, eqn)
{
    real source;

    real miu = 1.2567e-6;
    real OMIGA = 10.68e6;

    real xc[ND_ND];

    real r;
    real u;
    real v;


    C_CENTROID(xc, c, t);

    r = xc[1];

    u = C_U(c, t);
    v = C_V(c, t);


    if (r < 1.0e-10)
        r = 1.0e-10;


    source =
        miu
        * C_UDMI(c, t, 0)
        * OMIGA
        * C_UDSI(c, t, 1)

        -
        C_UDMI(c, t, 10)

        -
        miu
        * C_UDMI(c, t, 0)
        *
        (
            u * C_UDMI(c, t, 1)
            +
            v * C_UDMI(c, t, 2)
            +
            v * C_UDSI(c, t, 0) / r
            );


    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   UDS1 SOURCE - PLASMA
   ============================================================ */

DEFINE_SOURCE(source_uds1_plasma, c, t, dS, eqn)
{
    real source;

    real miu = 1.2567e-6;
    real OMIGA = 10.68e6;

    real xc[ND_ND];

    real r;
    real u;
    real v;


    C_CENTROID(xc, c, t);

    r = xc[1];

    u = C_U(c, t);
    v = C_V(c, t);


    if (r < 1.0e-10)
        r = 1.0e-10;


    source =
        -miu
        * C_UDMI(c, t, 0)
        * OMIGA
        * C_UDSI(c, t, 0)

        -
        C_UDMI(c, t, 11)

        -
        miu
        * C_UDMI(c, t, 0)
        *
        (
            u * C_UDMI(c, t, 3)
            +
            v * C_UDMI(c, t, 4)
            +
            v * C_UDSI(c, t, 1) / r
            );


    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   UDS0 SOURCE - AIR
   ============================================================ */

DEFINE_SOURCE(source_uds0_air, c, t, dS, eqn)
{
    real source;


    source =
        -C_UDMI(c, t, 10);


    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   UDS1 SOURCE - AIR
   ============================================================ */

DEFINE_SOURCE(source_uds1_air, c, t, dS, eqn)
{
    real source;


    source =
        -C_UDMI(c, t, 11);


    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   Z POTENTIAL VECTOR SOURCE
   ============================================================ */

DEFINE_SOURCE(z_potential_Vector, c, t, dS, eqn)
{
    real source;


    source =
        C_UDMI(c, t, 9);


    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   R POTENTIAL VECTOR SOURCE
   ============================================================ */

DEFINE_SOURCE(r_potential_Vector, c, t, dS, eqn)
{
    real source;


    source =
        C_UDMI(c, t, 8);


    dS[eqn] = 0.0;

    return source;
}


/* ============================================================
   JOULE HEATING SOURCE
   ============================================================ */

DEFINE_SOURCE(energy_Joule, c, t, dS, eqn)
{
    real source;


    source =
        C_UDMI(c, t, 7);


    dS[eqn] = 0.0;

    return source;
}