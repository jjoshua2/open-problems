// Compile with -I../code for the archived square-196 solver.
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

struct Weight {
    Par2 original;
    double scale, quadratic;
    double operator()(const Obs2 &o) const {
        if (scale < 0) return original.F(o);
        double u = o.E - original.m;
        return 1 - scale * original.t * u + quadratic * original.s * (u*u + o.W - original.w);
    }
};

void rebuild(State &s) {
    vector<int> x(s.spin);
    s.set(x.data());
}

// Full target amplitudes retain the sign. No modified guide enters the energy.
double neighbor(const State &s, State &a, int i, int j, double r, bool delicate,
                Near nr, vector<double> &h, Obs2 &p) {
    if (delicate || std::abs(r) < 1.e-6) {
        vector<int> y(s.spin);
        std::swap(y[i], y[j]);
        a.set(y.data());
        // s must be canonical for the phase of this fresh determinant.
        State parent(s.L);
        parent.set(s.spin.data());
        r = a.sg * parent.sg * ((i+j)%2 ? -1 : 1) * std::exp(a.lg - parent.lg);
    } else {
#ifdef REFERENCE
        a.assign(s);
        a.swap(i,j);
#else
        pivot(s,a,i,j);
#endif
    }
    p = eval(a,nr,h);
    return r;
}

double local(const State &s, State &a, Near nr, vector<double> &h, const Weight &weight,
             Obs2 o, double F, double *basis) {
    const Lat &l=s.L;
    double value=0,diag=0,sw=0;
    for (int b=0; b<l.nb; ++b) {
        int i=l.bi[b], j=l.bj[b];
        if (s.spin[i]==s.spin[j]) { value += .25*l.J[b]; diag+=.25*l.J[b]; continue; }
        if (s.spin[i]<0) std::swap(i,j);
        Obs2 p;
        double r = neighbor(s,a,i,j,s.ratio(i,j),o.R>1.e6,nr,h,p);
        double u=p.E-weight.original.m;
        sw += .5*l.J[b]*r*(u*u+p.W-weight.original.w);
        diag -= .25*l.J[b];
        value += .5*l.J[b]*r*weight(p)/F - .25*l.J[b];
    }
    double u=o.E-weight.original.m;
    *basis = sw + diag*(u*u+o.W-weight.original.w);
    return value;
}
}

extern "C" void mixed(int n, int nb, int *bi, int *bj, double *J, double *f,
                      int *ptr, int *idx, double *tw, int chains, long seed, int burn,
                      int count, int thin, int *x, double *out, int *xs, double *stats, double *basis,
                      double mix, double scale, double quadratic) {
    if (n!=196 || nb!=784) return;
    int degrees[196]={};
    for(int b=0;b<nb;b++) {
        if(bi[b]<0 || bi[b]>=n || bj[b]<0 || bj[b]>=n) return;
        if(++degrees[bi[b]]>8 || ++degrees[bj[b]]>8) return;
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
        Obs2 o{};
        double F=0,G=0;
        double *st=stats+6*c;
        bool valid=true;
        for (int t=-burn;t<count*thin && valid;++t) {
            if (t==-burn || t%8==0) {
                rebuild(s);
                o=eval(s,nr,h);
                F=weight(o);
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
                if (!direct) {
                    if (r*r<rand()) continue;
                    z=guide.F(s.elx(i,j))/G;
                    if (!std::isfinite(z)) { st[5]=1; valid=false; break; }
                    if (z==0 || z*z<rand()) continue;
                }
                Obs2 p;
                r=neighbor(s,a,i,j,r,o.R>1.e6,nr,h,p);
                double f2=weight(p);
                double y=direct ? r*f2/F : f2/F/z;
                if (!std::isfinite(y)) { st[5]=1; valid=false; break; }
                if (y*y<rand() || y==0) continue;
                if (st[4]==0) st[4]=(t+burn)*n+k+1;
                if (t>=0) st[direct ? 2 : 3]++;
                s.assign(a);
                F=f2;
                o=p;
                G=guide.F({p.E,p.R});
            }
            if (t<0 || t%thin!=thin-1 || !valid) continue;
            size_t sample=size_t(c)*count+t/thin;
            // Fresh reconstruction for every measured draw.
            rebuild(s);
            o=eval(s,nr,h);
            F=weight(o);
            G=guide.F({o.E,o.R});
            double *q=out+5*sample;
            q[0]=o.E; q[1]=o.R; q[2]=o.W; q[3]=F;
            q[4]=local(s,a,nr,h,weight,o,F,basis+sample);
            std::copy(s.spin.begin(),s.spin.end(),xs+n*sample);
        }
    }
}
