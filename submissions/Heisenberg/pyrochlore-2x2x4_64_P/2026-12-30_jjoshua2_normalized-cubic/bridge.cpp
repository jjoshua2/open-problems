// Compile with -I../code for the archived square-196 solver.
#include "pair.cpp"
#include <limits>

namespace {
#ifndef REFERENCE
#ifdef TRANSPORT
#include "transport.hpp"
#else
#include "fused.hpp"
#endif
#endif
Obs2 eval(const State &s, Near nr, vector<double> &h) {
#ifdef REFERENCE
    return obs2(s,nr,h);
#else
    return evaluate_all(s);
#endif
}

#include "node.hpp"
struct Weight {
    Par2 original;
    double scale, quadratic;
    double operator()(double u, double V) const {
        return 1 - scale * original.t * u + quadratic * original.s * V;
    }
};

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

double local(const State &s, State &a, Near nr, vector<double> &h, const Weight &weight,
             Obs2 o, double F, double V, double *basis, double *st) {
    const Lat &l=s.L;
    double value=0,diag=0,sw=0;
    for (int b=0; b<l.nb; ++b) {
        int i=l.bi[b], j=l.bj[b];
        if (s.spin[i]==s.spin[j]) { value += .25*l.J[b]; diag+=.25*l.J[b]; continue; }
        if (s.spin[i]<0) std::swap(i,j);
        Obs2 p;
        double r = neighbor(s,a,i,j,s.ratio(i,j),fragile(o),nr,h,p);
        double z1, v=moment(a,nr,h,weight.original,p,st,z1);
        sw += .5*l.J[b]*r*v;
        diag -= .25*l.J[b];
        value += .5*l.J[b]*r*weight(z1,v)/F - .25*l.J[b];
    }
    *basis = sw + diag*V;
    return value;
}
}

extern "C" void mixed(int n, int nb, int *bi, int *bj, double *J, double *f,
                      int *ptr, int *idx, double *tw, int chains, long seed, int burn,
                      int count, int thin, int *x, double *out, int *xs, double *stats, double *basis,
                      double mix, double scale, double quadratic) {
    if (n<4 || n>384 || n%2 || nb<1 || scale<0) return;
    int degrees[384]={};
    for(int b=0;b<nb;b++) {
        if(bi[b]<0 || bi[b]>=n || bj[b]<0 || bj[b]>=n) return;
        if(++degrees[bi[b]]>12 || ++degrees[bj[b]]>12) return;
    }
    Lat l{n,n/2,nb,bi,bj,J,f};
    Near nr{ptr,idx};
    Weight weight{{tw[0],tw[1],tw[2],tw[3],tw[4],0.,tw[7]},scale,quadratic};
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
                V=moment(s,nr,h,weight.original,o,st,U); F=weight(U,V);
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
                double z1, v=moment(a,nr,h,weight.original,p,st,z1);
                double f2=weight(z1,v);
                
    double ratio=std::sqrt((f2*f2+.02*(1+p.R)+.002*v*v)/(F*F+.02*(1+o.R)+.002*V*V));
    double y=direct ? r*ratio : ratio/z;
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
            V=moment(s,nr,h,weight.original,o,st,U); F=weight(U,V);
            G=guide.F({o.E,o.R});
            double *q=out+6*sample;
            q[0]=U+weight.original.m; q[1]=o.R; q[2]=o.W; q[3]=F;
            q[4]=0; q[5]=V;
            std::copy(s.spin.begin(),s.spin.end(),xs+n*sample);
        }
    }
}

// Deterministic test hook for a supplied matrix of square-196 configurations.
extern "C" void controls(int *bi,int *bj,double *J,double *f,double *tw,int count,
                          int *xs,double *out) {
    const Lat l{196,98,784,bi,bj,J,f};
    Weight weight{{tw[0],tw[1],tw[2],tw[3],tw[4],0.,tw[7]},.8,.64};
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<count;i++) {
        State s(l),a(l);
        s.set(xs+i*196);
        a.assign(s);
        vector<double> h(784);
        Near nr{nullptr,nullptr};
#ifndef REFERENCE
        double st[7]={},basis;
        const Obs2 o=eval(s,nr,h);
        double U;
        const double V=moment(s,nr,h,weight.original,o,st,U);
        const double F=weight(U,V);
        double *z=out+5*i;
        z[0]=s.lg+std::log(std::abs(F));
        int parity=0;
        for(int u:s.up) parity+=u;
        z[1]=(parity%2 ? -1:1)*s.sg*(F<0 ? -1:1);
        z[2]=local(s,a,nr,h,weight,o,F,V,&basis,st)/196;
        z[3]=st[6]; z[4]=o.R;
#endif
    }
}
