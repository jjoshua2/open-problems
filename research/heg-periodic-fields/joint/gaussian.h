// Raw unit-width, distinct dipole. Analytic gradient and full trace on square and cubic cells.
template<int D> double t6field(int n,double L,const double*x,double*g,double&lap,bool full){
 struct Edge {int i,j;double h[D],w[D],J[D][D];};
 static thread_local std::vector<Edge> E;E.clear();
 double G[128][D]={},A[128][D][D]={},s[128][D],c[128][D];
 double value=0.,k=2*M_PI/L;
 for(int i=0;i<n;i++)for(int a=0;a<D;a++){s[i][a]=sin(k*x[i*D+a]);c[i][a]=cos(k*x[i*D+a]);}
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
   double u[D],v[D],r[D],t=0.,div=0.,norm=0.;
   for(int a=0;a<D;a++){
     double p=s[i][a]*c[j][a]-s[j][a]*c[i][a],q=c[i][a]*c[j][a]+s[i][a]*s[j][a],z=1-q;
     double b=1+z/3+2*z*z/15,d=1./3+4*z/15;
     t+=z*(1+z/6+2*z*z/45);
     u[a]=p*b/k;v[a]=q*b+p*p*d;
     if(full){r[a]=k*p*(-b+3*q*d+4*p*p/15);div+=v[a];norm+=u[a]*u[a];}
   }
   double f=exp(-2*t/(k*k));
   E.emplace_back();auto&e=E.back();e.i=i;e.j=j;
   for(int a=0;a<D;a++){
     double w=e.h[a]=f*u[a];G[i][a]+=w;G[j][a]-=w;value-=2*w*w;
     if(full)e.w[a]=f*(r[a]-4*v[a]*u[a]+u[a]*(4*norm-2*div));
     for(int b=0;b<D;b++){
       double z=e.J[a][b]=f*((a==b?v[a]:0.)-2*u[a]*u[b]);
       if(full){A[i][a][b]+=z;A[j][a][b]+=z;lap-=4*z*z;}
     }
   }
 }
 for(int i=0;i<n;i++)for(int a=0;a<D;a++){
   value+=G[i][a]*G[i][a];
   if(full)for(int b=0;b<D;b++)lap+=2*A[i][a][b]*A[i][a][b];
 }
 for(auto&e:E)for(int a=0;a<D;a++){
    double y=G[e.i][a]-G[e.j][a]-2*e.h[a];
    if(full)lap+=4*y*e.w[a];
    for(int b=0;b<D;b++){
       double t=2*y*e.J[a][b];g[e.i*D+b]+=t;g[e.j*D+b]-=t;
    }
 }
 return value;
}
