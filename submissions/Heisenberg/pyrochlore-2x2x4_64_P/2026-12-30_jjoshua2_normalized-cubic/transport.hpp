// Build the pivoted matrix directly, avoiding the full copy before a swap.
// The input and output states must be distinct.
static void pivot(const State &s, State &a,int i,int j) {
    const int N=s.N, si=s.slot[i], sj=s.slot[j], ci=2*si;
    const double *row=s.blk(j);
    const double q0=row[ci],q1=row[ci+1],q2=row[N+ci],q3=row[N+ci+1];
    double d=1/(q0*q3-q1*q2), b0=q3*d,b1=-q1*d,b2=-q2*d,b3=q0*d;
    double *u=a.w.data(),*v=a.z.data();
    for(int c=0;c<N;c++) {
        u[c]=b0*row[c]+b1*row[N+c];
        v[c]=b2*row[c]+b3*row[N+c];
    }
    for(int k=0;k<N;k++) {
        const double *m=s.M.data()+k*N;
        double *dst=a.M.data()+k*N;
        if(k/2==sj) {
            if(k%2) {
                std::copy(v,v+N,dst);
                dst[ci]=-b2; dst[ci+1]=b3;
            } else {
                for(int c=0;c<N;c++) dst[c]=-u[c];
                dst[ci]=b0; dst[ci+1]=-b1;
            }
        } else {
            double r=m[ci],t=m[ci+1];
            #pragma omp simd
            for(int c=0;c<N;c++) dst[c]=m[c]-(r*u[c]+t*v[c]);
            dst[ci]=r*b0+t*b2;
            dst[ci+1]=-(r*b1+t*b3);
        }
    }
    a.spin=s.spin; a.slot=s.slot; a.up=s.up; a.dn=s.dn;
    a.spin[i]=-1; a.spin[j]=1; a.slot[i]=sj; a.slot[j]=si;
    a.up[si]=j; a.dn[sj]=i;
    // As in the original solver, lg and sg need a rebuild before use.
}

static double trace_square(const double *a, int n) {
    double sum=0;
    for (int r0=0;r0<n;r0+=32) {
        int re=std::min(n,r0+32);
        for(int c0=r0;c0<n;c0+=32) {
            int ce=std::min(n,c0+32);
            double t=0;
            for(int r=r0;r<re;r++) {
                const double *x=a+r*n;
                #pragma omp simd reduction(+:t)
                for(int c=c0;c<ce;c++) t+=x[c]*a[c*n+r];
            }
            sum+=r0==c0?t:2*t;
        }
    }
    return sum;
}

// Same all-bond W as obs2_all. Group the shared-bond correction by site.
// Square torus with four axial and four diagonal neighbors and no multiedges.
static Obs2 evaluate_all(const State &s, double *transport=nullptr) {
    const Lat &l=s.L;
    int n=s.n,N=s.N;
    static thread_local Work w;
    w.Y.assign(N*N,0.); w.P.resize(n*n); w.Y2.assign(n*n,0.);
    for(int i=0;i<n;i++) {
        const double *x=s.M.data()+2*i*N,*y=x+N;
        double *p=w.P.data()+i*n;
        #pragma omp simd
        for(int j=0;j<n;j++) p[j]=x[2*j]*y[2*j+1]-x[2*j+1]*y[2*j];
    }
    struct Edge {int slot; double J;};
    Edge same[384][12];
    int count[384]={};
    double field[384]={};
    Obs2 o{};
    for(int b=0;b<l.nb;b++) {
        int i=l.bi[b],j=l.bj[b];
        double J=l.J[b];
        if(s.spin[i]==s.spin[j]) {
            same[i][count[i]++]={s.slot[j],J}; same[j][count[j]++]={s.slot[i],J};
            field[i]+=J; field[j]+=J;
            o.E+=J/4; continue;
        }
        field[i]-=J; field[j]-=J;
        if(s.spin[i]<0) std::swap(i,j);
        int p=s.slot[i],q=s.slot[j];
        double g=-.5*J, h=g*w.P[q*n+p];
        o.E+=h-J/4; o.R+=h*h;
        const double *x=s.blk(j),*y=x+N;
        double *u=w.Y.data()+2*p*N,*v=u+N;
        double v0=g*y[2*p+1],v1=-g*y[2*p],v2=-g*x[2*p+1],v3=g*x[2*p];
        #pragma omp simd
        for(int k=0;k<N;k++) {
            u[k]+=v0*x[k]+v2*y[k]; v[k]+=v1*x[k]+v3*y[k];
        }
        const double *src=w.P.data()+q*n;
        double *dst=w.Y2.data()+p*n;
        #pragma omp simd
        for(int k=0;k<n;k++) dst[k]+=g*src[k];
    }
    o.W=trace_square(w.Y2.data(),n)-trace_square(w.Y.data(),N);
    for(int b=0;b<l.nb;b++) {
        int i=l.bi[b],j=l.bj[b];
        if(s.spin[i]==s.spin[j]) continue;
        if(s.spin[i]<0) std::swap(i,j);
        double J=l.J[b],diag=-.5*(field[i]+field[j])-J;
        const double *p=w.P.data()+s.slot[j]*n;
        double D=-J;
        for(int k=0;k<count[i];k++) D+=same[i][k].J*p[same[i][k].slot];
        for(int k=0;k<count[j];k++) D+=same[j][k].J*w.P[same[j][k].slot*n+s.slot[i]];
        o.W-=.5*J*(.5*D+p[s.slot[i]]*diag);
        if(transport) {
            int v=s.slot[i];
            const double *x=s.blk(j), *y=x+N;
            double t0=0,t1=0,t2=0,t3=0,z=0;
            #pragma omp simd reduction(+:t0,t1,t2,t3)
            for(int k=0;k<N;k++) {
                const double *q=w.Y.data()+k*N+2*v;
                t0+=x[k]*q[0]; t1+=x[k]*q[1];
                t2+=y[k]*q[0]; t3+=y[k]*q[1];
            }
            #pragma omp simd reduction(+:z)
            for(int k=0;k<n;k++) z+=p[k]*w.Y2[k*n+v];
            double tr=y[2*v+1]*t0-x[2*v+1]*t2-y[2*v]*t1+x[2*v]*t3;
            transport[b]=o.E+diag+(.5*D+z-tr)/p[v];
        }
    }
    return o;
}
