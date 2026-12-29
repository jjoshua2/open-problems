// Fresh comparison for the switched first-order factor. Use the same 5%
// independent full-ratio proposals as in the quadratic sampler.
#include "../mix.cpp"

namespace {
double next_first(const State& s, State& trial, const Obs& o, int i, int j,
                  double r, Obs& z, bool &fresh) {
    fresh=o.R>1.e6 || std::abs(r)<1.e-6;
    if(!fresh) {
        z=s.elx(i,j);
        if(z.R<=1.e6 && std::isfinite(z.E)) return r;
        fresh=true;
    }
    auto y=s.spin;
    std::swap(y[i],y[j]);
    trial.set(y.data());
    State base(s.L);
    base.set(s.spin.data());
    z=trial.el();
    return trial.sg*base.sg*((i+j)%2?-1:1)*std::exp(trial.lg-base.lg);
}
}
extern "C" void first(int n,int nb,int *bi,int *bj,double *J,double *f,double *p,
                      int chains,long seed,int burn,int steps,int *x,double *out,int *xs,double *accept, double mix){
    Lat l{n,n/2,nb,bi,bj,J,f};
    Par P{p[0],p[1],p[2],p[3]};
    #pragma omp parallel for schedule(dynamic,1)
    for(int c=0;c<chains;c++) {
        State s(l),trial(l);
        s.set(x+c*n);
        Rng rng(seed*1000003L+c),coin(seed*1000003L+c+17179869184L);
        Obs o=s.el();
        bool valid=true;
        for(int t=-burn;t<2*steps && valid;t++) {
            if(t%8==0){ rebuild(s); o=s.el(); }
            double F=P.F(o);
            if(F==0 || !std::isfinite(F)) break;
            for(int k=0;k<n;k++) {
                int i,j;
                if(rng()<.2){ i=int(rng()*n); j=int(rng()*n); }
                else { int b=int(rng()*nb); i=bi[b]; j=bj[b]; }
                if(s.spin[i]==s.spin[j]) continue;
                if(s.spin[i]<0) std::swap(i,j);
                bool direct=coin()<mix, fresh;
                double r=s.ratio(i,j);
                Obs z{};
                // Rebuild both endpoints if either would be delicate before
                // using the ratio for either acceptance test.
                r=next_first(s,trial,o,i,j,r,z,fresh);
                double H=P.F(z);
                if(!std::isfinite(H)||!std::isfinite(r)){valid=false;break;}
                if(!direct && r*r<rng()) continue;
                double v=(direct?r:1.)*H/F;
                if(!std::isfinite(v)){valid=false;break;}
                if(v==0 || v*v<rng()) continue;
                if(fresh) s.assign(trial); else s.swap(i,j);
                F=H; o=z;
                if(t>=0) accept[c]+=1./(2*n*steps);
            }
            if(!valid || t<0 || !(t%2)) continue;
            rebuild(s); o=s.el(); F=P.F(o);
            double E=0;
            for(int b=0;b<nb;b++) {
                int i=bi[b],j=bj[b];
                if(s.spin[i]==s.spin[j]) {E+=.25*J[b]; continue;}
                if(s.spin[i]<0) std::swap(i,j);
                Obs z;
                bool fresh;
                double r=next_first(s,trial,o,i,j,s.ratio(i,j),z,fresh);
                E+=J[b]*(.5*r*P.F(z)/F-.25);
            }
            size_t pos=size_t(c)*steps+t/2;
            std::copy(s.spin.begin(),s.spin.end(),xs+n*pos);
            double *q=out+4*pos;
            q[0]=o.E; q[1]=o.R; q[2]=F; q[3]=E;
        }
    }
}
