// For canonical hosts, interpolate det(D) * [(H-m)^2 - w] phi/phi.
// All determinant minors and their fixed H images are affine along vv^T.
// Host E,R are still needed by the proposal guide. Never average energies.
static bool fragile(const Obs2 &o) {
    return o.R > 1.e3 || !std::isfinite(o.W) || !std::isfinite(o.E);
}
static double moment(const State &s, Near nr, vector<double> &h, const Par2 &q,
                     const Obs2 &o, double *counters, double &linear) {
    const double u=o.E-q.m;
    linear=u;
    if (!fragile(o)) return u*u+o.W-q.w;
    counters[6]++;
    const Lat &l=s.L;
    const int N=s.N;
    // Maximum cofactor in absolute value, obtained from the inverse block.
    double mag=0;
    int a=0,b=0;
    for (int j=0;j<s.n;j++) for(int i=0;i<s.n;i++) {
        double v=std::abs(s.M[(2*j+1)*N+2*i]);
        if (v>mag) { mag=v; a=s.up[i]; b=s.dn[j]; }
    }
    if (!(mag>0) || !std::isfinite(mag) || !std::isfinite(s.lg))
        return std::numeric_limits<double>::quiet_NaN();
    // |d B_ba| >= 2 keeps both displaced determinants away from the
    // singular point of this rank-one line. Recompute both from scratch.
    double d=std::max(.001,12./mag);
    vector<double> f(l.f,l.f+N*N);
    Lat shifted=l;
    shifted.f=f.data();
    State t(shifted);
    long double sum=0,first=0;
    for(double offset : {d,-d}) {
        for(int i:{a,b}) for(int j:{a,b}) f[i*N+j]=l.f[i*N+j]+offset;
        t.set(s.spin.data());
        Obs2 z=eval(t,nr,h);
        double v=z.E-q.m;
        long double ratio=t.sg*s.sg*std::exp(t.lg-s.lg);
        first+=ratio*v;
        sum+=ratio*(v*v+z.W-q.w);
    }
    linear=double(first*.5L);
    return double(sum*.5L);
}
