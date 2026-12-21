/* Extend27 controlled RF re-entry trial.
   Single-temperature 2D axisymmetric, LTE q01 air table, full mean inlet.
   Modes (control.txt):
     0: prescribed source applied; optional live RF diagnostic (no feedback)
     2: frozen RF heat/force blended with prescribed source (R1/R2)
     3: live sigma(T) feedback blended with frozen RF (R3)
   No local source clipping. All applied heat is normalized to the commanded power.
   Serial Fluent 2024 R2; one compute process. */
#include "udf.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
extern real air_electrical_conductivity_0_1atm(real);

#define PI90 3.14159265358979323846
#define MU90 (4e-7*PI90)
#define OM90 (2*PI90*1.76e6)
#define NR 96
#define NX 220
#define NN (NX*NR)
#define ZP 12
#define ZC 10
#define ZA 11
#define MAXC 30000
#define MAXMESH 14000
enum slots {SIG, AX, AR, BX, BR, AMPS, ASQ, JOULE, FRAD, FAX,
            AR2, BR2, ER, EI, JR, JI, BZR, BZI, BRR, BRI, USED, RAWFR, RAWFX};

#if !RP_HOST
typedef struct {double a,b;} Ph;
typedef struct {int zone,cell; double x,r,dv;} MeshRow;
static int nx,nr,nb,n,step90=0,last90=-1,ready90=0,bad90=0;
static double xx[NX],rr[NR],shield[NN],drive[NN];
static Ph mat[NN][NR+1],vec[NN];
static int coil_n=0,air_n=0,fluid_n=0;
static double coil_vol=0.0, peakT=0.0, sig_max_cur=0.0;
static double unit90=0.,current90=0.,I_req90=0.,I_act90=0.,P_act90=0.;
static double frozen_K=0.,frozen_I=0.,frozen_P=0.;
static int frozen_ready=0, frozen_saved=0, mesh_loaded=0, mesh_dumped=0, warn90=0, rejected90=0;
static int live_blend_init=0;
static double lq[MAXC], lfx[MAXC], lfr[MAXC];
static double oq[MAXC], ofx[MAXC], ofr[MAXC];
static double fq[MAXC], ffx[MAXC], ffr[MAXC];
static double fa[MAXC], fai[MAXC], fax[MAXC], far[MAXC], fbx[MAXC], fbr[MAXC];
static double fsig[MAXC], fcx[MAXC], fcr[MAXC];
static unsigned char fv[MAXC];
static MeshRow mref[MAXMESH];
static int mref_n=0, mref_count[3]={0,0,0};
static unsigned char mvalid[3][MAXC];
static double mx[3][MAXC], mr[3][MAXC], mdv[3][MAXC];
static int span(double *v,int k,double end,int m);

/* control defaults */
static int c_mode=0, c_diag_rf=1, c_rf_every=8, c_fixed_current=0;
static int c_load_frozen=0, c_save_frozen=0, c_check_mesh=1, c_dump_mesh=0;
static double c_lambda=0., c_force_lambda=0., c_fb_heat=0., c_fb_force=0.;
static double c_power=27000., c_current_set=0., c_current_warn=700., c_current_pause=800., c_current_hard=4000.;
static double c_fx_scale=1., c_fr_scale=1.;
static double c_live_omega=1.0;
static char c_frozen_file[256]="frozen_rf.csv";
static char c_frozen_meta[256]="frozen_meta.txt";

static int finite90(double v){return (v==v) && v<1.e300 && v>-1.e300;}
static int zone_slot(int id){return id==ZA?0:id==ZC?1:id==ZP?2:-1;}

static void fail90(const char *s){
    if(!bad90){
        FILE *fp=fopen("STOP.txt","w");
        if(fp){fprintf(fp,"step=%d\niter=%d\nreason=%s\n",step90,N_ITER,s);fclose(fp);}
    }
    Message0("\n[Extend27] STOP %s, halt iterations\n",s);bad90=1;
}

static void read_control(void){
    FILE *fp=fopen("control.txt","r");
    char key[64],val[256];
    if(!fp)return;
    while(fscanf(fp,"%63s %255s",key,val)==2){
        if(!strcmp(key,"mode"))sscanf(val,"%d",&c_mode);
        else if(!strcmp(key,"lambda"))sscanf(val,"%lf",&c_lambda);
        else if(!strcmp(key,"force_lambda"))sscanf(val,"%lf",&c_force_lambda);
        else if(!strcmp(key,"fb_heat"))sscanf(val,"%lf",&c_fb_heat);
        else if(!strcmp(key,"fb_force"))sscanf(val,"%lf",&c_fb_force);
        else if(!strcmp(key,"power"))sscanf(val,"%lf",&c_power);
        else if(!strcmp(key,"current_set"))sscanf(val,"%lf",&c_current_set);
        else if(!strcmp(key,"fixed_current"))sscanf(val,"%d",&c_fixed_current);
        else if(!strcmp(key,"diag_rf"))sscanf(val,"%d",&c_diag_rf);
        else if(!strcmp(key,"rf_every"))sscanf(val,"%d",&c_rf_every);
        else if(!strcmp(key,"load_frozen"))sscanf(val,"%d",&c_load_frozen);
        else if(!strcmp(key,"save_frozen"))sscanf(val,"%d",&c_save_frozen);
        else if(!strcmp(key,"check_mesh"))sscanf(val,"%d",&c_check_mesh);
        else if(!strcmp(key,"dump_mesh"))sscanf(val,"%d",&c_dump_mesh);
        else if(!strcmp(key,"current_warn"))sscanf(val,"%lf",&c_current_warn);
        else if(!strcmp(key,"current_pause"))sscanf(val,"%lf",&c_current_pause);
        else if(!strcmp(key,"current_hard"))sscanf(val,"%lf",&c_current_hard);
        else if(!strcmp(key,"force_x_scale"))sscanf(val,"%lf",&c_fx_scale);
        else if(!strcmp(key,"force_r_scale"))sscanf(val,"%lf",&c_fr_scale);
        else if(!strcmp(key,"live_omega"))sscanf(val,"%lf",&c_live_omega);
        else if(!strcmp(key,"frozen_file"))sscanf(val,"%255s",c_frozen_file);
        else if(!strcmp(key,"frozen_meta"))sscanf(val,"%255s",c_frozen_meta);
    }
    fclose(fp);
    if(c_lambda<0.)c_lambda=0.; if(c_lambda>1.)c_lambda=1.;
    if(c_force_lambda<0.)c_force_lambda=0.; if(c_force_lambda>1.)c_force_lambda=1.;
    if(c_fb_heat<0.)c_fb_heat=0.; if(c_fb_heat>1.)c_fb_heat=1.;
    if(c_fb_force<0.)c_fb_force=0.; if(c_fb_force>1.)c_fb_force=1.;
    if(c_rf_every<1)c_rf_every=8;
}

static void grid90(void){
    int k;
    xx[0]=-.12;
    k=span(xx,0,-.030,6); k=span(xx,k,0.,8);
    k=span(xx,k,.144,80); k=span(xx,k,.240,24);
    k=span(xx,k,.320,12); k=span(xx,k,.480,10);
    nx=span(xx,k,.960,16);
    rr[0]=0.; k=span(rr,0,.040,40); k=span(rr,k,.060,10);
    k=span(rr,k,.100,6); k=span(rr,k,.200,6);
    nr=span(rr,k,.480,8);
    nb=nr-1;n=(nx-1)*nb;
}
static int span(double *v,int k,double end,int m){
    double start=v[k];int j;
    for(j=1;j<=m;j++)v[k+j]=start+(end-start)*j/m;
    return k+m;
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
/* Symmetric flux form, mass lumping; see v1.3.0 derivation. */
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
static double paper_shape(const real x[ND_ND]){
    if(x[0]<0.051 || x[0]>0.084 || x[1]>=0.0375)return 0.;
    return 1.-x[1]/0.0375;
}
static int load_mesh_manifest(void){
    FILE *fp=fopen("mesh_manifest.csv","r");
    int z,c,k,count=0;double x,r,dv;
    if(!fp)return 0;
    memset(mvalid,0,sizeof(mvalid));mref_n=0;mref_count[0]=mref_count[1]=mref_count[2]=0;
    while(fscanf(fp,"%d %d %lf %lf %lf",&z,&c,&x,&r,&dv)==5){
        k=zone_slot(z);
        if(k<0||c<0||c>=MAXC||mref_n>=MAXMESH){fclose(fp);return 0;}
        mref[mref_n].zone=z;mref[mref_n].cell=c;mref[mref_n].x=x;mref[mref_n].r=r;mref[mref_n].dv=dv;
        mvalid[k][c]=1;mx[k][c]=x;mr[k][c]=r;mdv[k][c]=dv;mref_count[k]++;mref_n++;count++;
    }
    fclose(fp);
    return count>0;
}
static int load_frozen(void){
    FILE *fp,*fm;
    int c,count=0;double xmm,r,q,fx,fr,a,b,ax,ar,bx,br,sig;
    memset(fv,0,sizeof(fv));
    fp=fopen(c_frozen_file,"r");
    if(!fp)return 0;
    while(fscanf(fp,"%d %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",
                 &c,&xmm,&r,&q,&fx,&fr,&a,&b,&ax,&ar,&bx,&br,&sig)==13){
        if(c<0||c>=MAXC){fclose(fp);return 0;}
        fv[c]=1;fcx[c]=xmm*0.001;fcr[c]=r;
        fq[c]=q;ffx[c]=fx;ffr[c]=fr;
        fa[c]=a;fai[c]=b;fax[c]=ax;far[c]=ar;fbx[c]=bx;fbr[c]=br;fsig[c]=sig;
        count++;
    }
    fclose(fp);
    if(count!=fluid_n){Message0("[Extend27] frozen rows %d != fluid %d\n",count,fluid_n);return 0;}
    fm=fopen(c_frozen_meta,"r");
    if(!fm)return 0;
    if(fscanf(fm,"%lf %lf %lf",&frozen_K,&frozen_I,&frozen_P)!=3){fclose(fm);return 0;}
    fclose(fm);
    if(!(finite90(frozen_K)&&frozen_K>0.&&finite90(frozen_I)&&frozen_I>0.&&finite90(frozen_P)&&frozen_P>0.))return 0;
    frozen_ready=1;
    return 1;
}
static int write_frozen(Domain *d){
    FILE *fp,*fm;
    Thread *t;cell_t c;real x[ND_ND];
    int id;
    if(frozen_saved)return 1;
    thread_loop_c(t,d){
        id=THREAD_ID(t);
        if(id!=ZP)continue;
        fp=fopen(c_frozen_file,"w");
        if(!fp)return 0;
        begin_c_loop_int(c,t){
            C_CENTROID(x,c,t);
            fprintf(fp,"%d %.12g %.12g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                (int)c,(double)x[0]*1000.,(double)x[1],
                lq[c],lfx[c],lfr[c],C_UDSI(c,t,0),C_UDSI(c,t,1),
                C_UDMI(c,t,AX),C_UDMI(c,t,AR),C_UDMI(c,t,BX),C_UDMI(c,t,BR),C_UDMI(c,t,SIG));
        }end_c_loop_int(c,t)
        fclose(fp);break;
    }
    fm=fopen(c_frozen_meta,"w");
    if(!fm)return 0;
    fprintf(fm,"%.17g %.17g %.17g\n",unit90,I_act90,P_act90);
    fclose(fm);
    frozen_K=unit90;frozen_I=I_act90;frozen_P=P_act90;frozen_ready=1;frozen_saved=1;
    return 1;
}

/* Solve live unit RF using current temperature/sigma, scale to commanded power/current. */
static int solve_live(Domain *d,double Ptarget,int fixedI,double Iset,
                      double *Kout,double *Ireqout,double *Iactout,double *Pactout){
    int id;cell_t c;Thread *t;real x[ND_ND];
    double sig,a,b,ax,ar,bx,br,g,q,fx,fr,amp,Ireq,Iact,Pact,target;
    if(!(finite90(coil_vol)&&coil_vol>1.e-6)){fail90("coil volume invalid");return 0;}
    for(id=0;id<n;id++)drive[id]*=3./coil_vol;
    if(!solve90()){fail90("EM linear solve");return 0;}
    unit90=0.;
    thread_loop_c(t,d){
        if(THREAD_ID(t)!=ZP)continue;
        begin_c_loop_int(c,t){
            C_CENTROID(x,c,t);sample90(c,t,x);
            a=C_UDSI(c,t,0);b=C_UDSI(c,t,1);
            unit90+=PI90*OM90*OM90*(a*a+b*b)*C_UDMI(c,t,SIG)*C_VOLUME(c,t);
        }end_c_loop_int(c,t)
    }
    if(!(finite90(unit90)&&unit90>1.e-12)){fail90("K invalid or nonfinite");return 0;}
    Ireq=sqrt(Ptarget/unit90);
    if(!(finite90(Ireq)&&Ireq>0.)){fail90("I request invalid");return 0;}
    if(!fixedI && Ireq>c_current_hard){fail90("I request above hard limit");return 0;}
    Iact=fixedI?Iset:Ireq;
    if(!(finite90(Iact)&&Iact>0.)){fail90("I actual invalid");return 0;}
    if(Iact>c_current_hard){fail90("I actual above hard limit");return 0;}
    if(Iact>c_current_pause){fail90("I pause threshold");return 0;}
    if(Iact>c_current_warn)warn90=1;
    Pact=fixedI?unit90*Iact*Iact:Ptarget;
    if(!(finite90(Pact)&&Pact>1.)){fail90("P actual invalid");return 0;}
    amp=Iact;
    thread_loop_c(t,d){
        if(THREAD_ID(t)!=ZP)continue;
        begin_c_loop_int(c,t){
            C_CENTROID(x,c,t);
            a=C_UDSI(c,t,0)*amp;b=C_UDSI(c,t,1)*amp;
            C_UDSI(c,t,0)=a;C_UDSI(c,t,1)=b;
            ax=C_UDMI(c,t,AX)*amp;ar=C_UDMI(c,t,AR)*amp;
            bx=C_UDMI(c,t,BX)*amp;br=C_UDMI(c,t,BR)*amp;
            C_UDMI(c,t,AX)=ax;C_UDMI(c,t,AR)=ar;C_UDMI(c,t,BX)=bx;C_UDMI(c,t,BR)=br;
            sig=C_UDMI(c,t,SIG);
            C_UDMI(c,t,AMPS)=amp;C_UDMI(c,t,ASQ)=a*a+b*b;
            C_UDMI(c,t,AR2)=a/(x[1]*x[1]);C_UDMI(c,t,BR2)=b/(x[1]*x[1]);
            C_UDMI(c,t,ER)=OM90*b;C_UDMI(c,t,EI)=-OM90*a;
            C_UDMI(c,t,JR)=OM90*sig*b;C_UDMI(c,t,JI)=-OM90*sig*a;
            C_UDMI(c,t,BZR)=ar+a/x[1];C_UDMI(c,t,BZI)=br+b/x[1];
            C_UDMI(c,t,BRR)=-ax;C_UDMI(c,t,BRI)=-bx;
            g=.5*OM90*sig;q=g*OM90*(a*a+b*b);
            fx=g*(b*ax-a*bx);fr=g*(b*ar-a*br);
            C_UDMI(c,t,JOULE)=q;C_UDMI(c,t,FAX)=fx;C_UDMI(c,t,FRAD)=fr;
            lq[c]=q;lfx[c]=fx;lfr[c]=fr;
        }end_c_loop_int(c,t)
    }
    *Kout=unit90;*Ireqout=Ireq;*Iactout=Iact;*Pactout=Pact;
    (void)target;
    return 1;
}

static void write_refresh_header(FILE *fp){
    fprintf(fp,"step,mode,lambda,force_lambda,fb_heat,fb_force,K_W_A2,I_req_A,I_act_A,P_target_W,P7_raw_W,P20_applied_W,qraw_max_Wm3,xq_raw_mm,rq_raw_mm,qapp_max_Wm3,xq_app_mm,rq_app_mm,dq_abs_W,Fx_raw_int_N,Fr_raw_int_N,Fx_app_int_N,Fr_app_int_N,rejected,dq_abs_frac\n");
}
static void log_refresh(int it){
    Thread *t;cell_t c;real pos[ND_ND];FILE *fp;
    double dv,qr,qa,pm=0.,pma=0.,xr=0.,rrx=0.,xa=0.,ra=0.,xm=0.,rmx=0.,P7=0.,P20=0.,dqs=0.,fxr=0.,frr=0.,fxa=0.,fra=0.;
    t=Lookup_Thread(Get_Domain(1),ZP);
    begin_c_loop_int(c,t){
        C_CENTROID(pos,c,t);dv=2.*PI90*C_VOLUME(c,t);
        qr=lq[c];qa=C_UDMI(c,t,USED);
        P7+=dv*qr;P20+=dv*qa;dqs+=dv*fabs(qr-qa);
        fxr+=dv*lfx[c];frr+=dv*lfr[c];fxa+=dv*C_UDMI(c,t,FAX);fra+=dv*C_UDMI(c,t,FRAD);
        if(qr>pm){pm=qr;xr=pos[0];rrx=pos[1];}
        if(qa>pma){pma=qa;xa=pos[0];ra=pos[1];}
        xm+=dv*qa*pos[0];rmx+=dv*qa*pos[1];
    }end_c_loop_int(c,t)
    if(P20>0.){xm/=P20;rmx/=P20;}else{xm=rmx=0.;}
    fp=fopen("refresh.csv","a+");
    if(!fp)return;
    fseek(fp,0,SEEK_END);
    if(ftell(fp)==0)write_refresh_header(fp);
    fprintf(fp,"%d,%d,%.6g,%.6g,%.6g,%.6g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.7g,%.7g,%.9g,%.7g,%.7g,%.9g,%.9g,%.9g,%.9g,%.9g,%d,%.9g\n",
        step90,c_mode,c_lambda,c_force_lambda,c_fb_heat,c_fb_force,unit90,I_req90,I_act90,c_power,
        P7,P20,pm,xr*1000.,rrx*1000.,pma,xa*1000.,ra*1000.,dqs,fxr,frr,fxa,fra,rejected90,dqs/(P20+1.e-30));
    fclose(fp);
    (void)it;
}

static int refresh90(Domain *d){
    cell_t c;Thread *t;real x[ND_ND];int id,slot;
    double dv,sig,a,b,ax,ar,bx,br,g,q,fx,fr,amp,Ireq,Iact,Pact;
    double I0=0.,Ir=0.,If=0.,w0,wr,wf,wl,lam,fl,fh,ff,scaleF;
    double qa,fxa,fra, fscale;
    FILE *mf=NULL;
    read_control();
    if(!ready90){
        grid90();
        if(sizeof(real)!=8||ND_ND!=2||n_uds<2||n_udm<23){fail90("need 2ddp 2 UDS 23 UDM");return 0;}
#if RP_NODE
        if(compute_node_count!=1){fail90("one compute rank only");return 0;}
#endif
        if(c_check_mesh){if(!load_mesh_manifest()){fail90("mesh manifest missing/invalid");return 0;}mesh_loaded=1;}
    }
    memset(shield,0,sizeof(shield));memset(drive,0,sizeof(drive));
    coil_n=air_n=fluid_n=0;coil_vol=0.;peakT=0.;sig_max_cur=0.;
    if(c_dump_mesh&&!mesh_dumped){mf=fopen("mesh_seen.csv","w");if(!mf){fail90("mesh dump open");return 0;}}
    thread_loop_c(t,d){
        id=THREAD_ID(t);slot=zone_slot(id);
        if(slot<0||!THREAD_STORAGE(t,SV_UDM_I)||!THREAD_STORAGE(t,SV_UDS_I(0))||!THREAD_STORAGE(t,SV_UDS_I(1))){
            if(mf)fclose(mf);fail90("zone or storage mismatch");return 0;
        }
        begin_c_loop_int(c,t){
            if(c<0||c>=MAXC){if(mf)fclose(mf);fail90("cell id range");return 0;}
            C_CENTROID(x,c,t);dv=C_VOLUME(c,t);
            if(!(x[1]>0.&&x[1]<.409&&x[0]>=-1.e-6&&x[0]<.83&&dv>0.)){
                if(mf)fclose(mf);fail90("geometry");return 0;
            }
            if(c_check_mesh){
                if(!mvalid[slot][c]){if(mf)fclose(mf);fail90("mesh cell not in manifest");return 0;}
                if(fabs(mx[slot][c]-x[0])>1.e-7||fabs(mr[slot][c]-x[1])>1.e-7||
                   fabs(mdv[slot][c]-dv)>1.e-7*fmax(fabs(mdv[slot][c]),1.e-12)){
                    if(mf)fclose(mf);fail90("mesh coordinate mismatch");return 0;
                }
            }
            if(mf)fprintf(mf,"%d %d %.12g %.12g %.12g\n",id,(int)c,(double)x[0],(double)x[1],(double)dv);
            if(id==ZC){coil_n++;coil_vol+=dv/x[1];deposit90(x,dv,drive);}
            else if(id==ZP){
                fluid_n++;
                if(C_T(c,t)>peakT)peakT=C_T(c,t);
                sig=air_electrical_conductivity_0_1atm(C_T(c,t));
                if(!(finite90(sig)&&sig>=0.&&sig<1.e6)){if(mf)fclose(mf);fail90("invalid air conductivity");return 0;}
                if(sig>sig_max_cur)sig_max_cur=sig;
                C_UDMI(c,t,SIG)=sig;deposit90(x,dv*sig,shield);
            }else air_n++;
        }end_c_loop_int(c,t)
    }
    if(mf){fclose(mf);mesh_dumped=1;}
    if(c_check_mesh){
        if(coil_n!=mref_count[1]||air_n!=mref_count[0]||fluid_n!=mref_count[2]){
            fail90("zone cell counts changed");return 0;
        }
    }else{
        if(coil_n!=97||air_n!=3664||fluid_n!=8461){fail90("not chamber128 counts");return 0;}
    }
    if(!(finite90(peakT)&&peakT>=4550.&&peakT<=16000.)){fail90("hot start or overtemperature range");return 0;}
    if((c_mode==2||c_mode==3)&&c_load_frozen&&!frozen_ready){
        if(!load_frozen()){fail90("frozen file load failed");return 0;}
    }
    if((c_mode==2||c_mode==3)&&frozen_ready){
        int count=0;
        thread_loop_c(t,d){
            if(THREAD_ID(t)!=ZP)continue;
            begin_c_loop_int(c,t){
                C_CENTROID(x,c,t);
                if(!fv[c]||fabs(fcx[c]-x[0])>1.e-6||fabs(fcr[c]-x[1])>1.e-6){fail90("frozen mapping mismatch");return 0;}
                count++;
            }end_c_loop_int(c,t)
        }
        if(count!=fluid_n){fail90("frozen fluid count mismatch");return 0;}
    }
    if(c_mode==3 && !frozen_ready){fail90("mode3 needs frozen base");return 0;}
    /* Decide which RF state is live/frozen. */
    if(c_mode==0){
        if(c_diag_rf){
            if(!solve_live(d,c_power,c_fixed_current,c_current_set,&unit90,&Ireq,&Iact,&Pact))return 0;
        }else{
            unit90=0.;Ireq=0.;Iact=0.;Pact=0.;
            thread_loop_c(t,d){if(THREAD_ID(t)==ZP){begin_c_loop_int(c,t){lq[c]=lfx[c]=lfr[c]=0.;}end_c_loop_int(c,t)}}
        }
        I_req90=Ireq;I_act90=Iact;P_act90=Pact;
        if(c_save_frozen&&c_diag_rf&&!frozen_saved){if(!write_frozen(d)){fail90("frozen write failed");return 0;}}
    }else if(c_mode==2){
        if(!frozen_ready){
            /* compute once from current field */
            double Ktmp,Ireqtmp,Iacttmp,Pacttmp;
            if(!solve_live(d,c_power,c_fixed_current,c_current_set,&Ktmp,&Ireqtmp,&Iacttmp,&Pacttmp))return 0;
            frozen_K=Ktmp;frozen_I=Iacttmp;frozen_P=Pacttmp;
            unit90=frozen_K;I_req90=Ireqtmp;I_act90=Iacttmp;P_act90=Pacttmp;
            /* lq/lfx/lfr hold raw fields at P_act; copy into frozen arrays */
            thread_loop_c(t,d){
                if(THREAD_ID(t)!=ZP)continue;
                begin_c_loop_int(c,t){
                    C_CENTROID(x,c,t);
                    fv[c]=1;fcx[c]=x[0];fcr[c]=x[1];
                    fq[c]=lq[c];ffx[c]=lfx[c];ffr[c]=lfr[c];
                    fa[c]=C_UDSI(c,t,0);fai[c]=C_UDSI(c,t,1);
                    fax[c]=C_UDMI(c,t,AX);far[c]=C_UDMI(c,t,AR);
                    fbx[c]=C_UDMI(c,t,BX);fbr[c]=C_UDMI(c,t,BR);
                    fsig[c]=C_UDMI(c,t,SIG);
                }end_c_loop_int(c,t)
            }
            if(c_save_frozen){if(!write_frozen(d)){fail90("frozen write failed");return 0;}}
            frozen_ready=1;
        }else{
            /* scale frozen fields to current commanded power if different */
            fscale=c_power/frozen_P;
            Iact=sqrt(c_power/frozen_K);
            if(!(finite90(Iact)&&Iact>0.)){fail90("frozen I invalid");return 0;}
            unit90=frozen_K;I_req90=Iact;I_act90=Iact;P_act90=c_power;
            thread_loop_c(t,d){
                if(THREAD_ID(t)!=ZP)continue;
                begin_c_loop_int(c,t){
                    lq[c]=fq[c]*fscale;lfx[c]=ffx[c]*fscale;lfr[c]=ffr[c]*fscale;
                }end_c_loop_int(c,t)
            }
        }
    }else if(c_mode==3){
        if(!frozen_ready){fail90("mode3 frozen base missing");return 0;}
        if(!solve_live(d,c_power,c_fixed_current,c_current_set,&unit90,&Ireq,&Iact,&Pact))return 0;
        I_req90=Ireq;I_act90=Iact;P_act90=Pact;
        if(c_live_omega<0.999999){
            if(!live_blend_init){
                thread_loop_c(t,d){
                    if(THREAD_ID(t)!=ZP)continue;
                    begin_c_loop_int(c,t){oq[c]=lq[c];ofx[c]=lfx[c];ofr[c]=lfr[c];}end_c_loop_int(c,t)
                }
                live_blend_init=1;
            }else{
                thread_loop_c(t,d){
                    if(THREAD_ID(t)!=ZP)continue;
                    begin_c_loop_int(c,t){
                        lq[c]=oq[c]+c_live_omega*(lq[c]-oq[c]);
                        lfx[c]=ofx[c]+c_live_omega*(lfx[c]-ofx[c]);
                        lfr[c]=ofr[c]+c_live_omega*(lfr[c]-ofr[c]);
                        oq[c]=lq[c];ofx[c]=lfx[c];ofr[c]=lfr[c];
                    }end_c_loop_int(c,t)
                }
            }
        }
    }else{
        fail90("unknown mode");return 0;
    }
    current90=I_act90;

    /* Normalize prescribed shape and RF raw shape. */
    thread_loop_c(t,d){
        if(THREAD_ID(t)!=ZP)continue;
        begin_c_loop_int(c,t){
            C_CENTROID(x,c,t);dv=2.*PI90*C_VOLUME(c,t);
            I0+=dv*paper_shape(x);
        }end_c_loop_int(c,t)
    }
    if(!(I0>0.)){fail90("prescribed shape zero");return 0;}
    thread_loop_c(t,d){
        if(THREAD_ID(t)!=ZP)continue;
        begin_c_loop_int(c,t){
            dv=2.*PI90*C_VOLUME(c,t);Ir+=dv*lq[c];
        }end_c_loop_int(c,t)
    }
    if(c_mode==3){
        thread_loop_c(t,d){
            if(THREAD_ID(t)!=ZP)continue;
            begin_c_loop_int(c,t){dv=2.*PI90*C_VOLUME(c,t);If+=dv*fq[c];}end_c_loop_int(c,t)
        }
        if(!(Ir>0.&&If>0.)){fail90("live/frozen raw integral zero");return 0;}
    }
    if(c_mode==2&&!frozen_ready){fail90("mode2 internal frozen state missing");return 0;}

    lam=c_lambda;fl=c_force_lambda;fscale=c_power/(frozen_P>0.?frozen_P:1.);
    thread_loop_c(t,d){
        if(THREAD_ID(t)!=ZP)continue;
        begin_c_loop_int(c,t){
            C_CENTROID(x,c,t);dv=2.*PI90*C_VOLUME(c,t);
            w0=paper_shape(x)/I0;
            wr=Ir>0.?lq[c]/Ir:0.;
            if(c_mode==0){
                qa=c_power*w0;
                C_UDMI(c,t,USED)=qa;
                C_UDMI(c,t,FAX)=0.;C_UDMI(c,t,FRAD)=0.;
                C_UDMI(c,t,RAWFR)=lfr[c];C_UDMI(c,t,RAWFX)=lfx[c];
            }else if(c_mode==2){
                qa=c_power*((1.-lam)*w0+lam*wr);
                scaleF=(c_power>0.&&frozen_K>0.)?(I_act90*I_act90)/(frozen_I*frozen_I):fscale;
                fxa=fl*scaleF*ffx[c]*c_fx_scale;
                fra=fl*scaleF*ffr[c]*c_fr_scale;
                C_UDMI(c,t,USED)=qa;C_UDMI(c,t,FAX)=fxa;C_UDMI(c,t,FRAD)=fra;
                C_UDMI(c,t,RAWFR)=lfr[c];C_UDMI(c,t,RAWFX)=lfx[c];
                C_UDSI(c,t,0)=fa[c];C_UDSI(c,t,1)=fai[c];
                C_UDMI(c,t,AX)=fax[c];C_UDMI(c,t,AR)=far[c];C_UDMI(c,t,BX)=fbx[c];C_UDMI(c,t,BR)=fbr[c];
                C_UDMI(c,t,SIG)=fsig[c];
                a=fa[c];b=fai[c];ax=fax[c];ar=far[c];bx=fbx[c];br=fbr[c];sig=fsig[c];
                C_UDMI(c,t,AMPS)=I_act90;C_UDMI(c,t,ASQ)=a*a+b*b;
                C_UDMI(c,t,AR2)=a/(x[1]*x[1]);C_UDMI(c,t,BR2)=b/(x[1]*x[1]);
                C_UDMI(c,t,ER)=OM90*b;C_UDMI(c,t,EI)=-OM90*a;
                C_UDMI(c,t,JR)=OM90*sig*b;C_UDMI(c,t,JI)=-OM90*sig*a;
                C_UDMI(c,t,BZR)=ar+a/x[1];C_UDMI(c,t,BZI)=br+b/x[1];
                C_UDMI(c,t,BRR)=-ax;C_UDMI(c,t,BRI)=-bx;
                C_UDMI(c,t,JOULE)=lq[c];
            }else{ /* mode 3 */
                wf=If>0.?fq[c]/If:0.;wl=Ir>0.?lq[c]/Ir:0.;
                qa=P_act90*((1.-lam)*w0+lam*((1.-c_fb_heat)*wf+c_fb_heat*wl));
                scaleF=(frozen_I>0.)?(I_act90/frozen_I)*(I_act90/frozen_I):fscale;
                fxa=fl*((1.-c_fb_force)*scaleF*ffx[c]+c_fb_force*lfx[c])*c_fx_scale;
                fra=fl*((1.-c_fb_force)*scaleF*ffr[c]+c_fb_force*lfr[c])*c_fr_scale;
                C_UDMI(c,t,USED)=qa;C_UDMI(c,t,FAX)=fxa;C_UDMI(c,t,FRAD)=fra;
                C_UDMI(c,t,RAWFR)=lfr[c];C_UDMI(c,t,RAWFX)=lfx[c];
                C_UDMI(c,t,JOULE)=lq[c];
            }
        }end_c_loop_int(c,t)
    }
    ready90=1;
    log_refresh(N_ITER);
    return 1;
}

static void monitor90(Domain *d,int it){
    Thread *t;cell_t c;face_t f;real pos[ND_ND];
    double dv,qr,qa,peak=0.,p=0.,dep=0.,pm=0.,xp=0.,rp=0.,hot=0.,front=0.,u=0.;
    double inlet=0.,out=0.,back=0.,flux,enth=0.,dqs=0.;
    double qrmax=0.,xqr=0.,rqr=0.,fxr=0.,frr=0.,fxa=0.,fra=0.,work=0.,fabsr=0.,sigrf=0.;
    FILE *fp;int clipped=0;
    t=Lookup_Thread(d,ZP);
    begin_c_loop_int(c,t){
        C_CENTROID(pos,c,t);dv=2.*PI90*C_VOLUME(c,t);
        qr=lq[c];qa=C_UDMI(c,t,USED);
        if(!(finite90(qr)&&finite90(qa)&&qa>=0.&&qa<1.e13)){fail90("invalid heat");return;}
        p+=dv*qa;dep+=dv*qr;dqs+=dv*fabs(qr-qa);
        if(C_T(c,t)>peak)peak=C_T(c,t);
        if(C_U(c,t)>u)u=C_U(c,t);
        if(C_T(c,t)>4550.)hot+=dv*qa;
        if(pos[0]<.15)front+=dv*qa;
        if(qa>pm){pm=qa;xp=pos[0];rp=pos[1];}
        if(qr>qrmax){qrmax=qr;xqr=pos[0];rqr=pos[1];}
        fxr+=dv*lfx[c];frr+=dv*lfr[c];fabsr+=dv*fabs(lfr[c]);
        if(C_UDMI(c,t,SIG)>sigrf)sigrf=C_UDMI(c,t,SIG);
        fxa+=dv*C_UDMI(c,t,FAX);fra+=dv*C_UDMI(c,t,FRAD);
        work+=dv*(C_U(c,t)*C_UDMI(c,t,FAX)+C_V(c,t)*C_UDMI(c,t,FRAD));
    }end_c_loop_int(c,t)
    if(!(peak>=4550.&&peak<=16000.)){fail90("controlled thermal range");return;}
    thread_loop_f(t,d){
        int zid=THREAD_ID(t);
        if((zid!=15&&zid!=16&&zid!=14)||!THREAD_STORAGE(t,SV_FLUX))continue;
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
    if(ftell(fp)==0)
        fprintf(fp,"iter,step,I_A,K_W_A2,P7_W,P20_W,Tmax_K,Umax_ms,qmax_Wm3,xq_mm,rq_mm,hot,front,in_kg_s,out_kg_s,back_kg_s,Hout_pos_W,clip,dq_W,fixed,mode,lambda,force_lambda,fb_heat,fb_force,I_req_A,I_act_A,P_target_W,P7_raw_W,P20_applied_W,qraw_max_Wm3,xq_raw_mm,rq_raw_mm,Fx_raw_int_N,Fr_raw_abs_int_N,Fx_app_int_N,Fr_app_abs_int_N,work_lorentz_W,sigma_max_Sm,sigma_rf_max_Sm,frozen_K_W_A2,frozen_I_A,power_W,current_warn,current_pause,rejected_live,dq_abs_frac\n");
    fprintf(fp,"%d,%d,%.11g,%.11g,%.11g,%.11g,%.11g,%.10g,%.11g,%.7g,%.7g,%.9g,%.9g,%.10g,%.10g,%.10g,%.9g,%d,%.9g,%d,%d,%.6g,%.6g,%.6g,%.6g,%.9g,%.9g,%.9g,%.11g,%.11g,%.11g,%.7g,%.7g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.11g,%.11g,%.11g,%d,%.9g\n",
        it,step90,current90,unit90,dep,p,peak,u,pm,xp*1000.,rp*1000.,hot/(p+1.e-20),front/(p+1.e-20),inlet,out-back,back,enth,clipped,dqs,c_fixed_current,
        c_mode,c_lambda,c_force_lambda,c_fb_heat,c_fb_force,I_req90,I_act90,c_power,dep,p,qrmax,xqr*1000.,rqr*1000.,
        fxr,frr,fxa,fra,work,sig_max_cur,
        sigrf,frozen_K,frozen_I,c_power,c_current_warn,c_current_pause,rejected90,dqs/(p+1.e-30));
    fclose(fp);
    if(step90==1||step90%100==0)
        Message0("[Extend27] step %d mode %d I=%.5g P7=%.6g P20=%.6g Tmax=%.6g inlet=%.7g\n",step90,c_mode,current90,dep,p,peak,inlet);
}
#endif

DEFINE_ADJUST(my_adjust,d)
{
#if !RP_HOST
    int it=N_ITER;
    if(bad90||!Data_Valid_P()||it==last90)return;
    last90=it;
    read_control();
    if(step90%c_rf_every==0 && !refresh90(d))return;
    step90++;monitor90(d,it);
#endif
}
DEFINE_ON_DEMAND(icp_reset)
{
#if !RP_HOST
    ready90=step90=bad90=frozen_ready=frozen_saved=mesh_loaded=mesh_dumped=warn90=0;last90=-1;live_blend_init=0;
    memset(fv,0,sizeof(fv));memset(mvalid,0,sizeof(mvalid));
#endif
}
DEFINE_ON_DEMAND(icp_hold_current)
{
#if !RP_HOST
    if(ready90)c_fixed_current=1;
#endif
}
DEFINE_ON_DEMAND(icp_resume)
{
#if !RP_HOST
    c_fixed_current=0;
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
/* Yu 2014 reduced wall model retained from q01_prescribed. */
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