#include <array>
#include "pair.cpp"
#include <limits>

namespace {
#ifndef REFERENCE
#include "fused.hpp"
#endif
Obs2 eval(const State &s, Near nr, vector<double> &h) {
#ifdef REFERENCE
    return obs2(s,nr,h);
#else
    return evaluate_all(s);
#endif
}

#include "node.hpp"
void rebuild(State &s) {
    vector<int> x(s.spin);
    s.set(x.data());
}

// Full target amplitudes retain the sign. No modified guide enters the energy.
double neighbor(const State &s, State &a, int i, int j, double r, bool delicate,
                Near nr, vector<double> &h, Obs2 &p) {
    if (!delicate && std::abs(r)>=1.e-6) {
#ifdef REFERENCE
        a.assign(s);
        a.swap(i,j);
#else
        pivot(s,a,i,j);
#endif
        p = eval(a,nr,h);
        if (!fragile(p)) return r;
    }
    {
        vector<int> y(s.spin);
        std::swap(y[i], y[j]);
        a.set(y.data());
        // s must be canonical for the phase of this fresh determinant.
        State parent(s.L);
        parent.set(s.spin.data());
        r = a.sg * parent.sg * ((i+j)%2 ? -1 : 1) * std::exp(a.lg - parent.lg);
    }
    p = eval(a,nr,h);
    return r;
}

// Signed basis times the same determinant. Include bounded parent and
// unrestricted degree-two Krylov columns. One group per distinct |f_ij|.
constexpr int width=25;
using Vector=std::array<double,width>;
Vector basis_at(const State& s,const Par2& q,Obs2 o,double u,double v,const int* group) {
    Vector x={q.F(o),1.,u,v};
    double diagonal=0;
    const Lat& l=s.L;
    for(int b=0;b<l.nb;b++){
        int i=l.bi[b],j=l.bj[b];
        double value=.25;
        if(s.spin[i]!=s.spin[j]){
            if(s.spin[i]<0)std::swap(i,j);
            value=-.25+.5*s.ratio(i,j);
        }
        x[4+group[b]]+=l.J[b]*value;
        diagonal+=.25*l.J[b]*s.spin[i]*s.spin[j];
    }
    double d=(diagonal+l.N/6.)/4.;
    for(int k=0;k<3;k++){
        for(int j=0;j<3;j++) x[16+3*k+j]=d*x[1+j];
        d*=(diagonal+l.N/6.)/4.;
    }
    return x;
}
double guide_norm(const Par2& q,Obs2 o,double u,double v){
    double base=q.F(o), k2=1-q.t*u+q.s*v;
    return std::sqrt(.5*(base*base+k2*k2)+.02*(1+o.R)+.002*v*v+.015*u*u);
}
// Every Hamiltonian image includes all opposite-spin bond exchanges.
// Divide X and Y by the positive bridge, never by a trial polynomial.
void measure(const State &s,State &a,Near nr,vector<double>& h,const Par2& q,
             Obs2 o,double U,double V,double F,const int* group,double* st,double* out) {
    auto x=basis_at(s,q,o,U,V,group);
    Vector y={};
    const Lat& l=s.L;
    double D=0;
    for(int b=0;b<l.nb;b++){
        int i=l.bi[b],j=l.bj[b];
        D+=.25*l.J[b]*s.spin[i]*s.spin[j];
        if(s.spin[i]==s.spin[j])continue;
        if(s.spin[i]<0)std::swap(i,j);
        Obs2 p;
        double r=neighbor(s,a,i,j,s.ratio(i,j),fragile(o),nr,h,p);
        double u,v=moment(a,nr,h,q,p,st,u);
        auto w=basis_at(a,q,p,u,v,group);
        for(int k=0;k<width;k++)y[k]+=.5*l.J[b]*r*w[k];
    }
    for(int k=0;k<width;k++){
        out[k]=x[k]/F;
        out[k+width]=(y[k]+D*x[k])/F;
    }
    out[2*width]=o.R;
    out[2*width+1]=F;
}
}

extern "C" void mixed(int n, int nb, int *bi, int *bj, double *J, double *f,
                      int *ptr, int *idx, double *tw, int chains, long seed, int burn,
                      int count, int thin, int *x, double *out, int *xs, double *stats, const int* group, double mix) {
    if (n<4 || n>384 || n%2 || nb<1) return;
    int degrees[384]={};
    for(int b=0;b<nb;b++) {
        if(bi[b]<0 || bi[b]>=n || bj[b]<0 || bj[b]>=n) return;
        if(++degrees[bi[b]]>12 || ++degrees[bj[b]]>12) return;
    }
    Lat l{n,n/2,nb,bi,bj,J,f};
    Near nr{ptr,idx};
    Par2 q{tw[0],tw[1],tw[2],tw[3],tw[4],0.,tw[7]};
    Par guide{tw[5],tw[1],tw[2],2.};
    #pragma omp parallel for schedule(dynamic,1)
    for (int c=0;c<chains;++c) {
        Rng rand(seed*1000003L+c), choose(seed*1000003L+c+17179869184L);
        State s(l),a(l);
        vector<double> h(nb);
        s.set(x+size_t(c)*n);
        a.assign(s);
        Obs2 o{};
        double F=0,G=0,V=0,U=0;
        double *st=stats+7*c;
        bool valid=true;
        for (int t=-burn;t<count*thin && valid;++t) {
            if (t==-burn || t%8==0) {
                rebuild(s);
                o=eval(s,nr,h);
                V=moment(s,nr,h,q,o,st,U); F=guide_norm(q,o,U,V);
                G=guide.F({o.E,o.R});
            }
            if (F==0 || !std::isfinite(F)) { st[5]=1; break; }
            for (int k=0;k<n;++k) {
                int i,j;
                if (rand()<.2) { i=int(rand()*n); j=int(rand()*n); }
                else { int b=int(rand()*nb); i=bi[b]; j=bj[b]; }
                if (s.spin[i]==s.spin[j]) continue;
                if (s.spin[i]<0) std::swap(i,j);
                bool direct = mix==1 || (mix>0 && choose()<mix);
                double r=s.ratio(i,j), z=1.;
                if (t>=0) st[direct ? 0 : 1]++;
                Obs2 p{};
                // Avoid a near-singular pivot in either direction. Use
                // the same freshly evaluated host ratio for both stages.
                bool fresh=fragile(o) || std::abs(r)<1.e-6;
                if (fresh) r=neighbor(s,a,i,j,r,true,nr,h,p);
                if (!direct) {
                    if (r*r<rand()) continue;
                    Obs test=fresh ? Obs{p.E,p.R} : s.elx(i,j);
                    if (!fresh && (test.R>1.e6 || !std::isfinite(test.E))) {
                        r=neighbor(s,a,i,j,r,true,nr,h,p);
                        test={p.E,p.R};
                        fresh=true;
                    }
                    z=guide.F(test)/G;
                    if (!std::isfinite(z)) { st[5]=1; valid=false; break; }
                    if (z==0 || z*z<rand()) continue;
                }
                if (!fresh) r=neighbor(s,a,i,j,r,false,nr,h,p);
                double z1, v=moment(a,nr,h,q,p,st,z1);
                double f2=guide_norm(q,p,z1,v);
                double y=direct ? r*f2/F : f2/F/z;
                if (!std::isfinite(y)) { st[5]=1; valid=false; break; }
                if (y*y<rand() || y==0) continue;
                if (st[4]==0) st[4]=(t+burn)*n+k+1;
                if (t>=0) st[direct ? 2 : 3]++;
                s.assign(a);
                F=f2; V=v; U=z1;
                o=p;
                G=guide.F({p.E,p.R});
            }
            if (t<0 || t%thin!=thin-1 || !valid) continue;
            size_t sample=size_t(c)*count+t/thin;
            // Fresh reconstruction for every measured draw.
            rebuild(s);
            o=eval(s,nr,h);
            V=moment(s,nr,h,q,o,st,U); F=guide_norm(q,o,U,V);
            G=guide.F({o.E,o.R});
            measure(s,a,nr,h,q,o,U,V,F,group,st,out+sample*(2*width+2));
            std::copy(s.spin.begin(),s.spin.end(),xs+n*sample);
        }
    }
}

// Deterministic test hook for a supplied matrix of square-196 configurations.
