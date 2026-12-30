#include <cstdio>
#include <cstdint>
#include <array>
#include "bridge.cpp"
namespace {
constexpr int P=27; // 1,U,V,previous | cubic extras 4:15 | diagonal 15:26 | (H-m)V
using Row=std::array<double,P>;
int N,Lb,I[192],Jj[192];
double Jc[192],fmat[96*96],c[4],prev[3],T[192];
Lat lattice;
Par2 par;
Near unused{nullptr,nullptr};
struct Config {
    double mean,sigma,intercept,slope,tau;
    double q1(double u) const {return .25*(u-mean)/sigma;}
    double q2(double u,double v) const {return .25*(v-intercept-slope*u)/tau;}
};
struct Aux {
    vector<double> h;
    double stats[7]={};
    State scratch;
    Aux():h(Lb),scratch(lattice){}
};
double previous(const State& s,double u,double v) {
    double r=prev[0]*(1-c[0]*u+c[2]*v)+prev[1]+prev[2]*v;
    for(int k=0;k<Lb;k++) {
        int i=I[k],j=Jj[k];
        if(s.spin[i]==s.spin[j]) r+=.25*T[k];
        else {
            if(s.spin[i]<0)std::swap(i,j);
            r+=T[k]*(.5*s.ratio(i,j)-.25);
        }
    }
    return r;
}
struct Val {double u,v,d;};
double diagonal(const State& s) {
    double d=0;
    for(int k=0;k<Lb;k++) d+=.25*Jc[k]*s.spin[I[k]]*s.spin[Jj[k]];
    return d;
}
Val eval2(const State& s,Obs2 o,Aux& a) {
    double u;
    double v=moment(s,unused,a.h,par,o,a.stats,u);
    return {u,v,diagonal(s)};
}
// Linear images at a center. Also computes a three-step amplitude when
// this routine is used at an independently drawn adjacent configuration.
void action(const State& s,Obs2 o,Val w,Aux& a, Row& b, bool ref) {
    double d=w.d-c[1];
    b[0]=w.u;
    b[1]=w.v+c[3];
    b[2]=d*w.v;
    if(ref) b[3]=d*previous(s,w.u,w.v);
    for(int k=0;k<Lb;k++) {
        int i=I[k],j=Jj[k];
        if(s.spin[i]==s.spin[j]) continue;
        if(s.spin[i]<0)std::swap(i,j);
        Obs2 p;
        double r=.5*Jc[k]*neighbor(s,a.scratch,i,j,s.ratio(i,j),fragile(o),unused,a.h,p);
        double u;
        double v=moment(a.scratch,unused,a.h,par,p,a.stats,u);
        b[2]+=r*v;
        if(ref)b[3]+=r*previous(a.scratch,u,v);
    }
}
inline void mid(double z,double& f,double& g) {
    f=z*z/(1+z*z); g=f*z;
}
void cubic(const State& s,Obs2 o,Val w,Aux& a,const Config& pilot,Row& out,bool diag,const double *transport=nullptr) {
    double u=pilot.q1(w.u),v=pilot.q2(w.u,w.v);
    double a0=1/(1+u*u+v*v);
    out[4]=u*u*a0; out[5]=u*v*a0; out[6]=v*v*a0;
    out[7]=out[4]*u; out[8]=out[4]*v; out[9]=out[6]*u; out[10]=out[6]*v;
    mid(u,out[11],out[12]);
    out[13]=(w.d-c[1])*out[11]; out[14]=(w.d-c[1])*out[12];
    // D here is rescaled by 4/number of bonds. Affine changes keep this span.
    const double d=4*w.d/Lb;
    if(diag) {
        for(int z=0;z<3;z++) {
            double val=z==0?1.:z==1?u:v;
            out[15+z]=d*val; out[19+z]=d*d*val; out[23+z]=d*d*d*val;
        }
        out[18]=(w.d-c[1])*d; out[22]=out[18]*d;
    }
    double field[96]={};
    if(diag)for(int k=0;k<Lb;k++){
        auto i=I[k],j=Jj[k];
        field[i]+=Jc[k]*s.spin[i]*s.spin[j]; field[j]+=Jc[k]*s.spin[i]*s.spin[j];
    }
    for(int k=0;k<Lb;k++){
        int i=I[k],j=Jj[k];
        if(s.spin[i]==s.spin[j])continue;
        if(s.spin[i]<0)std::swap(i,j);
        double r=s.ratio(i,j),e;
        bool fresh=fragile(o)||std::abs(r)<1.e-6;
        if(!fresh && transport && o.R < 1.e4 && std::abs(r)>.0001 && std::abs(transport[k])<500) {
            e=transport[k];
        } else if(!fresh){
            Obs y=s.elx(i,j);
            e=y.E;
            fresh=y.R>1.e6||!std::isfinite(e);
        }
        if(fresh){
            Obs2 y;
            r=neighbor(s,a.scratch,i,j,r,true,unused,a.h,y);
            double z;
            moment(a.scratch,unused,a.h,par,y,a.stats,z);
            e=z+c[1];
        }
        double t=.5*Jc[k]*r,F,G;
        mid(pilot.q1(e-c[1]),F,G);
        out[13]+=t*F; out[14]+=t*G;
        if(diag){
            double dn=(w.d-.5*(field[i]+field[j])-Jc[k])*4/Lb;
            out[18]+=t*dn; out[22]+=t*dn*dn;
        }
    }
}
}
extern "C" int init(const char* path) {
    FILE *fh=fopen(path,"rb");
    if(!fh)return 1;
    auto read=[&](auto* p,size_t n){return fread(p,sizeof(*p),n,fh)==n;};
    bool ok=read(&N,1)&&(N==64||N==96)&&read(&Lb,1)&&Lb==192&&read(c,4)&&read(I,Lb)&&read(Jj,Lb)
        &&read(Jc,Lb)&&read(fmat,N*N)&&read(prev,3)&&read(T,Lb);
#ifdef PACKED
    auto start=ftell(fh);
    ok=ok&&!fseek(fh,0,SEEK_END)&&ftell(fh)-start==long(sizeof(int)+(P+5)*sizeof(double));
#else
    ok=ok&&fgetc(fh)==EOF;
#endif
    fclose(fh);
    if(!ok)return 2;
    int counts[96]={};
    for(int k=0;k<Lb;k++) if(I[k]<0||I[k]>=Jj[k]||Jj[k]>=N||++counts[I[k]]>12||++counts[Jj[k]]>12||Jc[k]!=1.) return 3;
    lattice={N,N/2,Lb,I,Jj,Jc,fmat};
    par={c[0],c[1],1,c[2],c[3],0,1};
    return 0;
}
extern "C" void draw(int chains,int seed,int warm,int burn,int len,int* x,double* raw,int* xs,double* stats) {
    #pragma omp parallel for schedule(static)
    for(int i=0;i<chains;i++) {
        State s(lattice);
        int* p=x+i*N;
        s.set(p); Rng r(400000007L*seed+i);
        double F=1;
        for(int k=0;k<warm;k++){
            if(k%8==0)rebuild(s);
            sweep(s,{0,0,1,2},false,F,r);
        }
        std::copy(s.spin.begin(),s.spin.end(),p);
    }
    double tw[8]={c[0],c[1],double(N)/3,c[2],c[3],.2,0,1};
    vector<double> basis(len*chains);
    mixed(N,Lb,I,Jj,Jc,fmat,nullptr,nullptr,tw,chains,seed,burn,len,2,x,raw,xs,stats,basis.data(),.05,1.,1.);
}
extern "C" void checkrows(int count,int* x,double* data) {
    #pragma omp parallel
    {
        State s(lattice); Aux aux;
        #pragma omp for schedule(static)
        for(int k=0;k<count;k++){
            s.set(x+N*k);
            Obs2 o=evaluate_all(s);
            Val w=eval2(s,o,aux);
            double z=previous(s,w.u,w.v);
            int parity=0;
            for(int i:s.up)parity+=i;
            double* p=data+k*6;
            p[0]=s.lg+std::log(std::abs(z));
            p[1]=(parity%2?-1.:1.)*s.sg*(z<0?-1:1);
            p[2]=w.u; p[3]=w.v; p[4]=z; p[5]=w.d;
        }
    }
}

// Raw basis and (H-m) actions in units of the signed host. The first four
// columns have exact actions. For the rest use all edges when samples=0,
// otherwise an unbiased, stratified sample of connected off-diagonal terms.
extern "C" void act(int count,int* xs,double* pc,int arm,int samples,long seed,double* xy) {
    Config pilot{pc[0],pc[1],pc[2],pc[3],pc[4]};
    #pragma omp parallel
    {
        State s(lattice),t(lattice); Aux a;
        #pragma omp for schedule(static)
        for(int z=0;z<count;z++) {
            Rng rng(seed*1000003L+z);
            s.set(xs+z*N);
            Obs2 os=evaluate_all(s);
            Val w=eval2(s,os,a);
            Row X{},Y{},sampled{};
            X[0]=1; X[1]=w.u; X[2]=w.v; X[3]=previous(s,w.u,w.v);
            action(s,os,w,a,Y,true);
            if(arm==3) X[26]=Y[2];
            else cubic(s,os,w,a,pilot,X,arm==2);
            int begin=arm==3?26:4, end=arm==3?27:(arm==2?26:15);
            for(int m=begin;m<end;m++)Y[m]=(w.d-c[1])*X[m];
            double total=0,cdf[192]; int left[192],right[192],num=0;
            for(int b=0;b<Lb;b++) {
                int i=I[b],j=Jj[b];
                if(s.spin[i]==s.spin[j])continue;
                if(s.spin[i]<0)std::swap(i,j);
                total+=.2+std::abs(s.ratio(i,j));
                left[num]=i; right[num]=j; cdf[num++]=total;
            }
            for(int m=0;m<4;m++)sampled[m]=(w.d-c[1])*X[m];
            int k=0;
            for(int q=0;q<(samples?samples:num);q++) {
                double alpha=.5;
                if(samples){
                    double v=total*(q+rng())/samples;
                    while(k<num-1 && cdf[k]<v)k++;
                    alpha*=total/(samples*(cdf[k]-(k?cdf[k-1]:0)));
                } else k=q;
                int i=left[k],j=right[k];
                Obs2 y;
                double r=neighbor(s,t,i,j,s.ratio(i,j),fragile(os),unused,a.h,y);
                Val h=eval2(t,y,a);
                sampled[0]+=alpha*r;
                sampled[1]+=alpha*r*h.u;
                sampled[2]+=alpha*r*h.v;
                sampled[3]+=alpha*r*previous(t,h.u,h.v);
                Row adj{};
                if(arm==3) {
                    Row B{};
                    action(t,y,h,a,B,false);
                    adj[26]=B[2];
                } else cubic(t,y,h,a,pilot,adj,arm==2);
                for(int m=begin;m<end;m++) Y[m]+=alpha*r*adj[m];
            }
            double den=std::hypot(1-c[0]*w.u+c[2]*w.v,std::sqrt(.02*(1+os.R)+.002*w.v*w.v));
            for(int m=0;m<P;m++) {
                xy[z*(2*P+4)+m]=X[m]/den;
                xy[z*(2*P+4)+P+m]=Y[m]/den;
                if(m<4)xy[z*(2*P+4)+2*P+m]=sampled[m]/den;
            }
        }
    }
}
