/* Chamber15 controlled trial / based on v1.3.0: single-temperature, 2ddp axisymmetric chamber.
   Peak phasors, exp(+i omega t), SI. Use ONE compute process.
   See cases/C90 for equations, approximations and verification.
   Air transport and equilibrium conductivity use the original project table. */
#include "udf.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
extern real air_electrical_conductivity_0_1atm(real);
#define PI90 3.14159265358979323846
#define MU90 (4e-7*PI90)
#define OM90 (2*PI90*1.76e6)
#define P90 30000.0
#define Q_GROWTH 1.12
#define EVERY 8
#define EM_RELAX 0.35
#define NR 96
#define NX 220
#define NN (NX*NR)
#define ZP 12
#define ZC 10
#define ZA 11
enum slots {SIG, AX, AR, BX, BR, AMPS, ASQ, JOULE, FRAD, FAX,
            AR2, BR2, ER, EI, JR, JI, BZR, BZI, BRR, BRI, USED, HOLDQ, LASTSIG};
#if !RP_HOST
typedef struct {double a,b;} Ph;
static int nx,nr,nb,n,step90=0,last90=-1,ready90=0,bad90=0;
static double xx[NX],rr[NR],shield[NN],drive[NN];
static Ph mat[NN][NR+1],vec[NN];
static double current90,unit90;
static int fixed90=0;
static void fail90(const char *s){
    Message0("\n[C90] STOP %s, halt iterations\n",s);bad90=1;
}
static int span(double *v,int k,double end,int m){
    double start=v[k];int j;
    for(j=1;j<=m;j++) v[k+j]=start+(end-start)*j/m;
    return k+m;
}
static void grid90(void){
    int k; xx[0]=-.12;
    k=span(xx,0,-.030,6); k=span(xx,k,0.,8);
    k=span(xx,k,.144,80); k=span(xx,k,.240,24);
    k=span(xx,k,.320,12); k=span(xx,k,.480,10);
    nx=span(xx,k,.960,16);
    rr[0]=0.; k=span(rr,0,.040,40); k=span(rr,k,.060,10);
    k=span(rr,k,.100,6); k=span(rr,k,.200,6);
    nr=span(rr,k,.480,8);
    nb=nr-1;n=(nx-1)*nb;
}
static int idx(int i,int j){return (i-1)*nb+j-1;}
static int locate90(double *v,int hi,double val){
    int lo=0,k;
    while(hi-lo>1){k=(hi+lo)/2;if(v[k]>val)hi=k;else lo=k;}
    return lo;
}
static void weights90(real *x,int *i,int *j,double *w){
    double u,v;
    *i=locate90(xx,nx,x[0]);*j=locate90(rr,nr,x[1]);
    u=(x[0]-xx[*i])/(xx[*i+1]-xx[*i]);
    v=(x[1]-rr[*j])/(rr[*j+1]-rr[*j]);
    w[0]=(1.-u)*(1.-v);w[1]=u*(1.-v);w[2]=(1.-u)*v;w[3]=u*v;
}
static void deposit90(real *x,double mass,double *dst){
    int i,j,k,r;double w[4];
    weights90(x,&i,&j,w);
    for(k=0;k<4;k++){r=j+k/2;if(r>0)dst[idx(i+k%2,r)]+=mass*w[k];}
}
/* Symmetric flux form of -div(r grad A) + A/r + i mu omega r sigma A.
   Mass lumping. The load is per ampere. Dirichlet axis and outer boundary. */
static int solve90(void){
    int i,j,k,l,p,end;
    double dxm,dxp,drm,drp,dx,dr,r,up,down,den,fa,fb;
    Ph *row,*other,z,v;
    for(i=1;i<nx;i++){
        dxm=xx[i]-xx[i-1];dxp=xx[i+1]-xx[i];dx=.5*(dxm+dxp);
        for(j=1;j<nr;j++){
            k=idx(i,j);row=mat[k];memset(row,0,(nb+1)*sizeof(Ph));
            r=rr[j];drm=r-rr[j-1];drp=rr[j+1]-r;dr=.5*(drm+drp);
            up=dx*(r+.5*drp)/drp;down=dx*(r-.5*drm)/drm;
            row[0].a=r*dr*(1./dxm+1./dxp)+up+down+dx*dr/r;
            row[0].b=MU90*OM90*shield[k];
            if(j+1<nr)row[1].a=-up;
            if(i+1<nx)row[nb].a=-r*dr/dxp;
            vec[k].a=MU90*drive[k];vec[k].b=0.;
        }
    }
    /* Complex symmetric elimination, one half-band, no conjugation. */
    for(k=0;k<n;k++){
        row=mat[k];z=row[0];den=z.a*z.a+z.b*z.b;
        if(!(den>1.e-35))return 0;
        row[0].a=z.a/den;row[0].b=-z.b/den;
        end=(k+nb<n)?nb:n-1-k;
        for(l=1;l<=end;l++){
            if(row[l].a==0. && row[l].b==0.)continue;
            fa=row[l].a*row[0].a-row[l].b*row[0].b;
            fb=row[l].a*row[0].b+row[l].b*row[0].a;
            other=mat[k+l];
            for(p=l;p<=end;p++){
                other[p-l].a-=fa*row[p].a-fb*row[p].b;
                other[p-l].b-=fb*row[p].a+fa*row[p].b;
            }
            vec[k+l].a-=fa*vec[k].a-fb*vec[k].b;
            vec[k+l].b-=fb*vec[k].a+fa*vec[k].b;
        }
    }
    for(k=n-1;k>=0;k--){
        row=mat[k];v=vec[k];end=k+nb<n?nb:n-1-k;
        for(l=1;l<=end;l++){
            v.a-=row[l].a*vec[k+l].a-row[l].b*vec[k+l].b;
            v.b-=row[l].b*vec[k+l].a+row[l].a*vec[k+l].b;
        }
        vec[k].a=v.a*row[0].a-v.b*row[0].b;
        vec[k].b=v.a*row[0].b+v.b*row[0].a;
    }
    return 1;
}

static Ph get90(int i,int j){
    Ph zero={0.,0.};
    if(i<=0||i>=nx||j<=0||j>=nr)return zero;
    return vec[idx(i,j)];
}
static void sample90(cell_t c,Thread *t,real *x){
    int i,j,k,l,m;double w[4],a=0.,b=0.,ax=0.,ar=0.,bx=0.,br=0.,f;
    Ph v,u;
    weights90(x,&i,&j,w);
    for(k=0;k<4;k++){
        l=i+k%2;m=j+k/2;
        v=get90(l,m);a+=w[k]*v.a;b+=w[k]*v.b;
        v=get90(l+1,m);u=get90(l-1,m);f=w[k]/(xx[l+1]-xx[l-1]);
        ax+=f*(v.a-u.a);bx+=f*(v.b-u.b);
        v=get90(l,m+1);
        if(!m){ar+=w[k]*v.a/rr[1];br+=w[k]*v.b/rr[1];}
        else{
            u=get90(l,m-1);f=w[k]/(rr[m+1]-rr[m-1]);
            ar+=f*(v.a-u.a);br+=f*(v.b-u.b);
        }
    }
    C_UDSI(c,t,0)=a;C_UDSI(c,t,1)=b;
    C_UDMI(c,t,AX)=ax;C_UDMI(c,t,AR)=ar;
    C_UDMI(c,t,BX)=bx;C_UDMI(c,t,BR)=br;
}
static int refresh90(Domain *d){
    cell_t c;Thread *t;real x[ND_ND];
    double sig,amp,q,dv,a,b,ax,ar,bx,br,g,peak=0.,vol=0.,target;
    int id,fluid=0,coil=0,air=0;
    if(!ready90){
        grid90();
        if(sizeof(real)!=8||ND_ND!=2||n_uds<2||n_udm<23){fail90("need 2ddp 2 UDS 23 UDM");return 0;}
#if RP_NODE
        if(compute_node_count!=1){fail90("one compute rank only");return 0;}
#endif
    }
    memset(shield,0,sizeof(shield));memset(drive,0,sizeof(drive));
    thread_loop_c(t,d){
        id=THREAD_ID(t);
        if((id!=ZA&&id!=ZC&&id!=ZP)||((id==ZP)!=(FLUID_THREAD_P(t)!=0))||
           !THREAD_STORAGE(t,SV_UDM_I)||!THREAD_STORAGE(t,SV_UDS_I(0))||!THREAD_STORAGE(t,SV_UDS_I(1))){
            fail90("zone or storage mismatch");return 0;
        }
        begin_c_loop_int(c,t){
            C_CENTROID(x,c,t);dv=C_VOLUME(c,t);
            if(!(x[1]>0. && x[1]<.409 && x[0]>=-1e-6 && x[0]<.83 && dv>0.)){fail90("geometry");return 0;}
            if(id==ZC){
                coil++;deposit90(x,dv,drive);vol+=dv/x[1];
            }else if(id==ZP){
                fluid++;
                if(C_T(c,t)>peak)peak=C_T(c,t);
                sig=air_electrical_conductivity_0_1atm(C_T(c,t));
                if(!(sig>=0. && sig<1e6)){fail90("invalid air conductivity");return 0;}
                C_UDMI(c,t,SIG)=sig;deposit90(x,dv*sig,shield);
            }else air++;
        }end_c_loop_int(c,t)
    }
    if(coil!=97||air!=3664||fluid!=8461||vol<1.45e-4||vol>1.55e-4){fail90("not chamber 128");return 0;}
    if(peak<4550.||peak>16000.){fail90("hot start required or overtemperature");return 0;}
    for(id=0;id<n;id++)drive[id]*=3./vol;
    if(!solve90()){fail90("EM linear solve");return 0;}
    unit90=0.;
    thread_loop_c(t,d){
        begin_c_loop_int(c,t){
            C_CENTROID(x,c,t);sample90(c,t,x);
            if(THREAD_ID(t)==ZP){
                a=C_UDSI(c,t,0);b=C_UDSI(c,t,1);
                unit90+=PI90*OM90*OM90*(a*a+b*b)*C_UDMI(c,t,SIG)*C_VOLUME(c,t);
            }
        }end_c_loop_int(c,t)
    }
    if(!(unit90>P90/(2000.*2000.) && unit90<1e5)){fail90("load outside supported range");return 0;}
    target=sqrt(P90/unit90);
    if(!fixed90)current90=target;
    amp=current90;
    thread_loop_c(t,d){
        begin_c_loop_int(c,t){
            C_CENTROID(x,c,t);a=C_UDSI(c,t,0)*amp;b=C_UDSI(c,t,1)*amp;
            C_UDSI(c,t,0)=a;C_UDSI(c,t,1)=b;
            ax=(C_UDMI(c,t,AX)*=amp);ar=(C_UDMI(c,t,AR)*=amp);
            bx=(C_UDMI(c,t,BX)*=amp);br=(C_UDMI(c,t,BR)*=amp);
            sig=THREAD_ID(t)==ZP?C_UDMI(c,t,SIG):0.;
            C_UDMI(c,t,SIG)=sig;C_UDMI(c,t,AMPS)=amp;C_UDMI(c,t,ASQ)=a*a+b*b;
            C_UDMI(c,t,AR2)=a/(x[1]*x[1]);C_UDMI(c,t,BR2)=b/(x[1]*x[1]);
            C_UDMI(c,t,ER)=OM90*b;C_UDMI(c,t,EI)=-OM90*a;
            C_UDMI(c,t,JR)=OM90*sig*b;C_UDMI(c,t,JI)=-OM90*sig*a;
            C_UDMI(c,t,BZR)=ar+a/x[1];C_UDMI(c,t,BZI)=br+b/x[1];
            C_UDMI(c,t,BRR)=-ax;C_UDMI(c,t,BRI)=-bx;
            g=.5*OM90*sig;
            q=g*OM90*(a*a+b*b);
            C_UDMI(c,t,JOULE)=q;
            C_UDMI(c,t,FRAD)=g*(b*ar-a*br);
            C_UDMI(c,t,FAX)=g*(b*ax-a*bx);
        }end_c_loop_int(c,t)
    }
    ready90=1;return 1;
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
   UDS transport equations. Their fields now carry solved phasors. */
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
DEFINE_ON_DEMAND(export_em_state)
{
#if !RP_HOST
    Domain *d=Get_Domain(1);Thread *t;cell_t c;real x[ND_ND];
    FILE *fp=fopen("em_input.txt","w");
    if(!fp){fail90("bridge export file");return;}
    fprintf(fp,"%d 12222\n",step90);
    thread_loop_c(t,d){
        begin_c_loop_int(c,t){
            int zone=THREAD_ID(t);
            double sig=(zone==ZP)?air_electrical_conductivity_0_1atm(C_T(c,t)):0.;
            C_CENTROID(x,c,t);
            fprintf(fp,"%d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                    zone,(int)c,x[0],x[1],2.*PI90*C_VOLUME(c,t),sig,C_T(c,t),zone==ZP?C_U(c,t):0.,zone==ZP?C_V(c,t):0.,zone==ZP?C_P(c,t):0.,zone==ZP?C_H(c,t):0.);
        }end_c_loop_int(c,t)
    }
    fclose(fp);
#endif
}
