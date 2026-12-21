/* Q01 / v1 final: prescribed 27 kW, full mean inlet, LTE 10 kPa air.
   Serial Fluent 2024 R2 only. No electromagnetic or Lorentz feedback.
   UDM 0 conductivity; 7 prescribed q; 20 applied q; other slots zero.
   See cases/Q01 and the final report for limits and provenance. */
#include "udf.h"
#include <math.h>
#include <stdio.h>
extern real air_electrical_conductivity_0_1atm(real);
#define PI90 3.14159265358979323846
#define P90 27000.0
#define Q_GROWTH 1.12
#define EVERY 8
#define EM_RELAX 0.35
#define ZP 12
#define ZC 10
#define ZA 11
enum slots {SIG, AX, AR, BX, BR, AMPS, ASQ, JOULE, FRAD, FAX,
            AR2, BR2, ER, EI, JR, JI, BZR, BZI, BRR, BRI, USED, HOLDQ, LASTSIG};
#if !RP_HOST
static int step90=0,last90=-1,ready90=0,bad90=0,fixed90=0;
static double current90=0.,unit90=0.;
static void fail90(const char *s){Message0("\n[C90] STOP %s, halt iterations\n",s);bad90=1;}
static double paper_shape(const real x[ND_ND])
{
    if(x[0]<0.051 || x[0]>0.084 || x[1]>=0.0375) return 0.;
    return 1.-x[1]/0.0375;
}
static int refresh90(Domain *d)
{
    Thread *t=Lookup_Thread(d,ZP);
    cell_t c;
    real x[ND_ND];
    double integral=0.;
    begin_c_loop_int(c,t){
        C_CENTROID(x,c,t);
        integral+=2.*PI90*C_VOLUME(c,t)*paper_shape(x);
    }end_c_loop_int(c,t)
    if(!(integral>0.)){fail90("prescribed heat source has zero support");return 0;}
    begin_c_loop_int(c,t){
        C_CENTROID(x,c,t);
        for(int k=0;k<23;k++)if(k!=USED)C_UDMI(c,t,k)=0.;
        C_UDMI(c,t,SIG)=air_electrical_conductivity_0_1atm(C_T(c,t));
        C_UDMI(c,t,JOULE)=P90*paper_shape(x)/integral;
        C_UDMI(c,t,FAX)=0.;
        C_UDMI(c,t,FRAD)=0.;
        C_UDMI(c,t,AMPS)=0.;
    }end_c_loop_int(c,t)
    current90=unit90=0.;
    ready90=1;
    return 1;
}
static void monitor90(Domain *d,int it){
    Thread *t;cell_t c;face_t f;real pos[ND_ND];
    double dv,q,prev,qu,cap,peak=0.,p=0.,dep=0.,pm=0.,xp=0.,rp=0.,hot=0.,front=0.,u=0.;
    double inlet=0.,out=0.,back=0.,flux,enth=0.,dqs=0.;
    FILE *fp;int clipped=0;
    t=Lookup_Thread(d,ZP);
    begin_c_loop_int(c,t){
        C_CENTROID(pos,c,t);dv=2.*PI90*C_VOLUME(c,t);
        q=C_UDMI(c,t,JOULE);prev=C_UDMI(c,t,USED);
        qu=prev+EM_RELAX*(q-prev);cap=Q_GROWTH*prev+2.e5;
        if(qu>cap){qu=cap;clipped++;}
        if(!(qu>=0. && qu<1.e13)){fail90("invalid heat");return;}
        C_UDMI(c,t,USED)=qu;
        p+=dv*q;dep+=dv*qu;dqs+=dv*fabs(q-qu);
        if(C_T(c,t)>peak)peak=C_T(c,t);
        if(C_U(c,t)>u)u=C_U(c,t);
        if(C_T(c,t)>4550.)hot+=dv*qu;
        if(pos[0]<.15)front+=dv*qu;
        if(qu>pm){pm=qu;xp=pos[0];rp=pos[1];}
    }end_c_loop_int(c,t)
    if(peak<4550.||peak>16000.){fail90("controlled thermal range");return;}
    thread_loop_f(t,d){
        int zid=THREAD_ID(t);
        if((zid!=15 && zid!=16 && zid!=14)||!THREAD_STORAGE(t,SV_FLUX))continue;
        begin_f_loop(f,t){
            flux=2.*PI90*F_FLUX(f,t);
            if(zid==15||zid==16)inlet-=flux;
            else if(flux>0.)out+=flux;
            else back-=flux;
            if(flux>0.)enth+=flux*C_H(F_C0(f,t),THREAD_T0(t));
        }end_f_loop(f,t)
    }
    fp=fopen("c90.csv","a+");
    if(!fp){fail90("log file");return;}
    fseek(fp,0,SEEK_END);
    if(ftell(fp)==0)fprintf(fp,"iter,step,I_A,K_W_A2,P7_W,P20_W,Tmax_K,Umax_ms,qmax_Wm3,xq_mm,rq_mm,hot,front,in_kg_s,out_kg_s,back_kg_s,Hout_pos_W,clip,dq_W,fixed\n");
    fprintf(fp,"%d,%d,%.11g,%.11g,%.11g,%.11g,%.11g,%.10g,%.11g,%.7g,%.7g,%.9g,%.9g,%.10g,%.10g,%.10g,%.9g,%d,%.9g,%d\n",
        it,step90,current90,unit90,p,dep,peak,u,pm,xp*1000.,rp*1000.,hot/(dep+1.e-20),front/(dep+1.e-20),inlet,out-back,back,enth,clipped,dqs,fixed90);
    fclose(fp);
    if(step90==1||step90%100==0)
        Message0("[C90 v1.3] step %d I=%.5g P7=%.6g P20=%.6g Tmax=%.6g inlet=%.7g\n",step90,current90,p,dep,peak,inlet);
}
#endif
DEFINE_ADJUST(my_adjust,d)
{
#if !RP_HOST
    int it=N_ITER;
    if(bad90||!Data_Valid_P()||it==last90)return;
    last90=it;
    if(step90%EVERY==0 && !refresh90(d))return;
    step90++;monitor90(d,it);
#endif
}
DEFINE_ON_DEMAND(icp_reset)
{
#if !RP_HOST
    ready90=step90=bad90=fixed90=0;last90=-1;
#endif
}
DEFINE_ON_DEMAND(icp_hold_current)
{
#if !RP_HOST
    if(ready90)fixed90=1;
#endif
}
DEFINE_ON_DEMAND(icp_resume)
{
#if !RP_HOST
    fixed90=0;
#endif
}
static real frozen90(cell_t c,Thread *t,real *ds,int eqn,int slot){
    ds[eqn]=0.;
#if !RP_HOST
    if(ready90&&!bad90&&THREAD_ID(t)==ZP)return C_UDMI(c,t,slot);
#endif
    return 0.;
}
DEFINE_SOURCE(energy_Joule,c,t,dS,eqn)
{return frozen90(c,t,dS,eqn,USED);}
DEFINE_SOURCE(z_potential_Vector,c,t,dS,eqn)
{return frozen90(c,t,dS,eqn,FAX);}
DEFINE_SOURCE(r_potential_Vector,c,t,dS,eqn)
{return frozen90(c,t,dS,eqn,FRAD);}
/* Legacy hook names retained for importing the old case. Disable both
   UDS transport equations. Their inherited storage is not a solved electromagnetic field. */
DEFINE_SOURCE(source_uds0_plasma,c,t,dS,eqn)
{dS[eqn]=0.;return 0.;}
DEFINE_SOURCE(source_uds1_plasma,c,t,dS,eqn)
{dS[eqn]=0.;return 0.;}
DEFINE_SOURCE(source_uds0_air,c,t,dS,eqn)
{dS[eqn]=0.;return 0.;}
DEFINE_SOURCE(source_uds1_air,c,t,dS,eqn)
{dS[eqn]=0.;return 0.;}
DEFINE_SOURCE(source_uds0_coil,c,t,dS,eqn)
{dS[eqn]=0.;return 0.;}
DEFINE_SOURCE(source_uds1_coil,c,t,dS,eqn)
{dS[eqn]=0.;return 0.;}
/* Yu 2014 reduced wall model. Cell-to-face Fourier balance, 300--1500 K. */
DEFINE_PROFILE(yu14_wall,t,i)
{
#if !RP_HOST
    face_t f;
    real xf[ND_ND], xc[ND_ND], n[ND_ND];
    Thread *tc=THREAD_T0(t);
    begin_f_loop(f,t){
        cell_t c=F_C0(f,t);
        if (!FLUID_THREAD_P(tc)) {F_PROFILE(f,t,i)=300.;continue;}
        F_CENTROID(xf,f,t);
        C_CENTROID(xc,c,tc);
        F_AREA(n,f,t);
        double norm=sqrt(n[0]*n[0]+n[1]*n[1]);
        double dist=fabs((xf[0]-xc[0])*n[0]+(xf[1]-xc[1])*n[1])/fmax(norm,1.e-25);
        double T=C_T(c,tc), k=C_K_L(c,tc);
        double lo=300.,hi=fmin(1500.,T),m;
        if(xf[0]<1.e-8 || xf[1]>=.075 || (xf[1]>.03755 && T<=500.) || hi<=lo) {
            F_PROFILE(f,t,i)=300.;
            continue;
        }
        for(int it=0;it<26;it++){
            m=.5*(lo+hi);
            double conducted=k*(T-m)/fmax(dist,1.e-7);
            double radiated=.3*5.67e-8*m*m*m*m;
            if(conducted>radiated)lo=m;else hi=m;
        }
        F_PROFILE(f,t,i)=.5*(lo+hi);
    }end_f_loop(f,t)
#endif
}

/* Numerical outlet sensitivity for the paper's extrapolated flow variables.
   A zero-gradient temperature surrogate only matters during reverse flow. */
DEFINE_PROFILE(yu14_outlet_backflow_t,t,i)
{
#if !RP_HOST
    face_t f;
    Thread *tc=THREAD_T0(t);
    begin_f_loop(f,t){
        F_PROFILE(f,t,i)=fmax(300.,fmin(C_T(F_C0(f,t),tc),14000.));
    }end_f_loop(f,t)
#endif
}
