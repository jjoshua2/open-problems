// G, r^2 G and P share the torus geometry. W includes the fitted cross terms.
template<int D> double polar(int n,double L,const double*x,double*g,double&lap,bool full,const double*p){
 constexpr int M=3;
 auto sq=[](double x){return x*x;};
 struct Edge{int i,j;double f[M],df[M],d2f[M],u[D],v[D],r[D],div,norm;};
 static thread_local std::vector<Edge> E;E.clear();
 double G[128][D][M]={},A[128][D][D][M]={},s[128][D],c[128][D];
 double value=0.,k=2*M_PI/L;
 const double W[M][M]={{p[0],p[3]/2,p[4]/2},{p[3]/2,p[1],p[5]/2},{p[4]/2,p[5]/2,p[2]}};
 auto gram=[&](const double*v){return sq(v[0])*p[0]+sq(v[1])*p[1]+sq(v[2])*p[2]+v[0]*v[1]*p[3]+v[0]*v[2]*p[4]+v[1]*v[2]*p[5];};
 for(int i=0;i<n;i++)for(int a=0;a<D;a++){s[i][a]=sin(k*x[i*D+a]);c[i][a]=cos(k*x[i*D+a]);}
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
   E.emplace_back();auto&e=E.back();e.i=i;e.j=j;e.div=e.norm=0.;double t=0.;
   for(int a=0;a<D;a++){
     double sn=s[i][a]*c[j][a]-s[j][a]*c[i][a],q=c[i][a]*c[j][a]+s[i][a]*s[j][a],z=1-q;
     double b=1+z/3+2*z*z/15,d=1./3+4*z/15;
     t+=z*(1+z/6+2*z*z/45);e.u[a]=sn*b/k;e.v[a]=q*b+sn*sn*d;
     e.norm+=sq(e.u[a]);
     if(full){e.r[a]=k*sn*(-b+3*q*d+4*sn*sn/15);e.div+=e.v[a];}
   }
   t/=k*k;
   double R=sqrt(2*t+.09),z=1/(1+2.5*R),q=2.5*z,df=-2*q/R-1/(R*R);
   e.f[0]=exp(-2*t);e.f[1]=2*t*e.f[0];e.f[2]=sq(3.5*z)/R;
   e.df[0]=-2*e.f[0];e.df[1]=2*(e.f[0]-e.f[1]);e.df[2]=df*e.f[2];
   if(full){
     e.d2f[0]=4*e.f[0];e.d2f[1]=4*(e.f[1]-2*e.f[0]);
     e.d2f[2]=e.f[2]*(df*df+2/sq(R*R)+2*q*(q+1/R)/(R*R));
   }
   value-=2*e.norm*gram(e.f);
   for(int a=0;a<D;a++){
     for(int l=0;l<M;l++){double w=e.f[l]*e.u[a];G[i][a][l]+=w;G[j][a][l]-=w;}
     if(full)for(int b=0;b<D;b++){
       double z[M];
       for(int l=0;l<M;l++){
         double u=z[l]=(a==b?e.f[l]*e.v[a]:0.)+e.df[l]*e.u[a]*e.u[b];
         A[i][a][b][l]+=u;A[j][a][b][l]+=u;
       }
       lap-=4*gram(z);
     }
   }
 }
 for(int i=0;i<n;i++)for(int a=0;a<D;a++){
   value+=gram(G[i][a]);
   if(full)for(int b=0;b<D;b++)lap+=2*gram(A[i][a][b]);
 }
 for(auto&e:E){
   double dot=0.,v[D];
   for(int a=0;a<D;a++){
     double d[M],f=0.,q=0.,r=0.;
     for(int l=0;l<M;l++)d[l]=G[e.i][a][l]-G[e.j][a][l]-2*e.f[l]*e.u[a];
     for(int l=0;l<M;l++){
        double t=W[l][0]*d[0]+W[l][1]*d[1]+W[l][2]*d[2];
        f+=t*e.f[l];q+=t*e.df[l];if(full)r+=t*e.d2f[l];
     }
     v[a]=f*e.v[a];dot+=q*e.u[a];
     if(full)lap+=4*(f*e.r[a]+e.u[a]*(q*(2*e.v[a]+e.div)+r*e.norm));
   }
   for(int a=0;a<D;a++){double h=2*(v[a]+dot*e.u[a]);g[e.i*D+a]+=h;g[e.j*D+a]-=h;}
 }
 return value;
}
