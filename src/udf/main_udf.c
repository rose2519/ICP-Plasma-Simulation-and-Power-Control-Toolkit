#include "udf.h"
#include "math.h"

/* External function: 0.1 atm air electrical conductivity lookup */
extern real air_electrical_conductivity_0_1atm(real temp);

/* ====================== Power control parameters ====================== */
#define P_TARGET          30000.0    /* target Joule power (W) */
#define I_MAX             20000.0    /* hard current upper bound (A) */
#define T_MAX_PROTECT     10000.0    /* over-temperature protection (K) */

static real I_coil = 800;            /* initial coil current (A) */
/* previous step power P_c^{n-1}, init to target so that in ignition
   (actual power far below target) it is judged "decreasing" and takes
   the small-step current-ramp branch to ignite. */
static real Pc_prev = P_TARGET;
static int  log_counter = 0;         /* print throttle counter: every 100 steps */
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
            C_UDMI(c, t, 1) = 0.0;
            C_UDMI(c, t, 2) = 0.0;
            C_UDMI(c, t, 3) = 0.0;
            C_UDMI(c, t, 4) = 0.0;

            /* write current coil current into UDM-5 for in-run observation */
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
                * (C_UDSI(c, t, 0) * 0.0
                    - C_UDSI(c, t, 1) * 0.0);

            C_UDMI(c, t, 9) =
                -0.5 * OMIGA * C_UDMI(c, t, 0)
                * (C_UDSI(c, t, 0) * 0.0
                    - C_UDSI(c, t, 1) * 0.0);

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
                C_UDSI(c, t, 0) / r + 0.0;

            C_UDMI(c, t, 17) =
                C_UDSI(c, t, 1) / r + 0.0;

            /* Br */
            C_UDMI(c, t, 18) = -0.0;
            C_UDMI(c, t, 19) = -0.0;

            /* Total Joule power: original all-cell integration */
            P_total += C_UDMI(c, t, 7) * C_VOLUME(c, t);

            /* Track maximum temperature */
            if (temp > max_temp)
                max_temp = temp;
        }
        end_c_loop(c, t)
    }

    /* ====================== Closed-loop power control (Fig.4 three-stage beta) ====================== */
    if (max_temp < 4550.0)
    {
        /* Ignition stage: max temp below sigma-jump threshold (4550K),
           force current ramp to push temperature up until sigma jumps. */
        I_coil *= (1.0 + 0.0001);
        beta = 0.0;
    }
    else if (P_total > 1e-6)
    {
        real new_I;

        /* Fig.4: three-stage beta by current power vs target vs previous */
        if (P_total < P_TARGET && P_total < Pc_prev)
            beta = 0.0001;   /* below target and decreasing -> small-step rescue */
        else if (P_total >= P_TARGET && P_total >= Pc_prev)
            beta = 1.0;      /* at/above target and rising -> large-step pullback */
        else
            beta = 0.0;      /* trend improving -> freeze */

        /* Incremental current update: I^{n+1} = I^n + beta*(P/Pc^n - 1)*I^n */
        new_I = I_coil + beta * (P_TARGET / P_total - 1.0) * I_coil;

        /* Over-temperature protection (safety net): only allow decrease */
        if (max_temp > T_MAX_PROTECT && new_I > I_coil)
            new_I = I_coil;

        /* Safety lower bound */
        if (new_I < 0.0)
            new_I = 0.0;

        I_coil = new_I;
    }

    /* Hard current upper bound (unified for ignition and closed-loop) */
    if (I_coil > I_MAX)
        I_coil = I_MAX;

    /* Record this step's power for next step's comparison */
    Pc_prev = P_total;

    /* Throttled print: one line every 100 steps to avoid flooding */
    log_counter++;
    if (log_counter >= 100)
    {
        Message("[Power Control] Tmax=%.0f K | P=%.1f W | Target=%.0f W | "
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

/* =====================================
   Gaussian volumetric heat source (axisymmetric 2D)
   Attach via: Cell Zone Conditions -> zone 23 (plasma)
             -> Source Terms -> Energy -> gaussian_heat_source
   ===================================== */

/* Gaussian center axial coordinate (m) */
#define X_CENTER           0.0375

/* Gaussian half-widths (m): axial / radial */
#define AXIAL_WIDTH        0.015
#define RADIAL_WIDTH       0.008

/* Gaussian total power (W) */
#define GAUSSIAN_POWER     1000.0

/* pi constant (M_PI may not be defined under Fluent UDF) */
#define GAUSSIAN_PI        3.14159265358979

DEFINE_SOURCE(gaussian_heat_source, c, t, dS, eqn)
{
    real x[ND_ND];
    real dx;
    real r;
    real q0;
    real q;

    C_CENTROID(x, c, t);

    /* axial and radial coords (2D axisymmetric: x=axial, y=radial) */
    dx = x[0] - X_CENTER;
    r = x[1];

    /* normalization: axisymmetric volume integral 2*pi*int q*r dr dz = GAUSSIAN_POWER */
    q0 = GAUSSIAN_POWER /
         (pow(GAUSSIAN_PI, 1.5) *
          AXIAL_WIDTH * RADIAL_WIDTH * RADIAL_WIDTH);

    q = q0 * exp(
        -pow(dx / AXIAL_WIDTH, 2.0)
        -pow(r / RADIAL_WIDTH, 2.0)
    );

    /* source linearization */
    dS[eqn] = 0.0;

    return q;
}
