// Independent comparison on individual configurations. Rebuild the determinant
// after every first exchange and sum the second exchange explicitly via elx.
// Only for the frozen signed polynomial (the archived fade is a different state).
#include "pair.cpp"

static double factor(double e,double e2,const double *tw,double scale,double quadratic) {
    double u=e-tw[1];
    double b2=e2-2*tw[1]*e+tw[1]*tw[1]-tw[4];
    return 1.-scale*tw[0]*u+quadratic*tw[3]*b2;
}

static double second_ratio(const State &s,double e) {
    long double h2=0;
    const Lat &l=s.L;
    for(int k=0;k<l.nb;k++) {
        int i=l.bi[k], j=l.bj[k];
        if(s.spin[i]==s.spin[j]) {
            h2+=l.J[k]*e/4;
        } else {
            if(s.spin[i]<0) std::swap(i,j);
            h2+=l.J[k]*(.5*s.ratio(i,j)*s.elx(i,j).E - e/4);
        }
    }
    return h2;
}

extern "C" void audit(int n,int nb,int *bi,int *bj,double *J,double *f,double *tw,
                      double scale,double quadratic,int count,int *xs,double *out) {
    Lat l{n,n/2,nb,bi,bj,J,f};
    #pragma omp parallel for schedule(dynamic,1)
    for(int a=0;a<count;a++) {
        State s(l),neighbor(l);
        s.set(xs+a*n);
        long double h1=0,h2=0,numerator=0,diag=0;
        double max_drift=0;
        for(int b=0;b<nb;b++) {
            int i=bi[b],j=bj[b];
            if(s.spin[i]==s.spin[j]) { diag+=J[b]/4; continue; }
            diag-=J[b]/4;
            if(s.spin[i]<0) std::swap(i,j);
            vector<int> y=s.spin;
            std::swap(y[i],y[j]);
            neighbor.set(y.data());
            double r=s.sg*neighbor.sg*((i+j)%2?-1.:1.)*std::exp(neighbor.lg-s.lg);
            max_drift=std::max(max_drift,std::abs(s.ratio(i,j)-r)/std::max(1.,std::abs(r)));
            double e=neighbor.el().E, e2=second_ratio(neighbor,e);
            long double t=.5*J[b]*r;
            h1+=t;
            h2+=t*e;
            numerator+=t*factor(e,e2,tw,scale,quadratic);
        }
        h1+=diag;
        h2+=diag*h1;
        double F=factor(h1,h2,tw,scale,quadratic);
        double *q=out+a*4;
        q[0]=h1/n; q[1]=F; q[2]=(diag+numerator/F)/n; q[3]=max_drift;
    }
}
