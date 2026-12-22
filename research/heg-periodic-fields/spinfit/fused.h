// Fourier arrays after the 36-entry raw coefficient block. Prefix is gate order,
// orbital displacement coefficient and shape (b, envelope, epsilon), wave count.
template<int D> void spectra_terms(int n,double L,const double*x,const double*p,double &v,double *g,double &lap,bool full){
    int count=int(p[5]);if(!count)return;
    const double k=2*M_PI/L;
    double cr[D][41][128],si[D][41][128];
    for(int j=0;j<D;j++)for(int i=0;i<n;i++){
        double arg=k*x[D*i+j],c=cos(arg),s=sin(arg),a=1,b=0;
        for(int l=0;l<=20;l++){
            cr[j][20-l][i]=cr[j][20+l][i]=a;
            si[j][20-l][i]=-b;si[j][20+l][i]=b;
            double q=c*a-s*b;b=s*a+c*b;a=q;
        }
    }
    for(int t=0;t<count;t++){
        auto f=p+6+5*t;int h=int(f[0])+20,l=int(f[1])+20;
        double a[2]={},b[2]={},C[128],S[128];
        for(int j=0;j<2;j++){
            double A=0,B=0;
            #pragma omp simd reduction(+:A,B)
            for(int i=j*n/2;i<(j+1)*n/2;i++){
                double c=cr[0][h][i],s=si[0][h][i],d=cr[1][l][i],e=si[1][l][i];
                double u=c*d-s*e,r=c*e+s*d;
                if constexpr(D==3){double c3=cr[2][20+int(f[2])][i],s3=si[2][20+int(f[2])][i];double z=u*c3-r*s3;r=u*s3+r*c3;u=z;}
                A+=(C[i]=u);B+=(S[i]=r);
            }
            a[j]=A;b[j]=B;
        }
        double u=a[0]+a[1],r=b[0]+b[1],g0=a[0]-a[1],s=b[0]-b[1];
        double val=f[3]*((u*u+r*r)/n-1)+f[4]*((g0*g0+s*s)/n-1);
        v+=val;
        if(full)lap-=2*k*k*(f[0]*f[0]+f[1]*f[1]+f[2]*f[2])*val;
        for(int j=0;j<2;j++){
            double z=j?-f[4]:f[4],R=2*k*(f[3]*r+z*s)/n,U=2*k*(f[3]*u+z*g0)/n;
            for(int i=j*n/2;i<(j+1)*n/2;i++){
                double m=C[i]*R-S[i]*U;
                for(int a=0;a<D;a++)g[D*i+a]+=m*f[a];
            }
        }
    }
}
inline double saturate(double v,int order,double&h,double&j){
    if(order<0){h=1;j=0;return v;}
    double r=1/sqrt(1+v*v),u=v*r,a=asinh(v);h=r;j=-u*r*r;
    double cs[]={1./6,7./40,19./112};
    for(int i=0;i<order;i++){
        int m=3+2*i;double c=cs[i];
        a+=c*pow(u,m);h+=c*m*pow(u,m-1)*pow(r,3);
        j+=c*m*((m-1)*pow(u,m-2)*pow(r,6)-3*pow(u,m)*pow(r,4));
    }
    return a;
}
