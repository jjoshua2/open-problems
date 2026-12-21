// New amplitude on scaled Cartesian coordinates. p = [pair10,lower10,offset,scale,order].
template<int D> double dipole(int n,double L,bool tri,const double*x,const double*p,double*g,double&lap,bool full){
 constexpr int B=4;
 if(n<2 || n>128 || n%2) return -INFINITY;
 const double inv=1./3;
 double A[B][B],v=p[20],G[128*D]={},trace=0.;int f=10;
 for(int k=0;k<B;k++)for(int j=0;j<=k;j++)A[j][k]=A[k][j]=p[f++]*(j==k?1.:.5);
 struct Edge{int i,j;double u[D],w[B],q[B],r[B],t;};
 static thread_local std::vector<Edge> edges; if(edges.size()<size_t(n*(n-1)/2))edges.resize(n*(n-1)/2);int count=0;
 double field[128][B][D]={},jac[128][B][D][D]={};
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    double u[D];for(int a=0;a<D;a++)u[a]=x[i*D+a]-x[j*D+a];
    if(tri){u[1]*=2/sqrt(3.);u[0]-=u[1]*.5;}
    for(int a=0;a<D;a++)u[a]-=L*nearbyint(u[a]/L);
    if(tri){u[0]+=u[1]*.5;u[1]*=sqrt(3.)*.5;}
    double t=0;for(double &z:u){z*=inv;t+=z*z;}
    if(t>=1)continue;
    Edge &e=edges[count++];e.i=i;e.j=j;e.t=t;std::copy_n(u,D,e.u);
    double s=((i<n/2)==(j<n/2))?1.:-1.,b=1-t,y=t-.42,h=b*b*b,q=-3*b*b,r=6*b;
    double d1=0,d2=0;
    for(int k=0;k<5;k++){
        double a=p[k]+s*p[k+5];v+=a*h;d1+=a*q;d2+=a*r;
        if(k<2)for(int l=0;l<4;l+=2){
          int m=k+l;double c=l?s:1.;
          e.w[m]=h*c;e.q[m]=q*c;e.r[m]=r*c;
          for(int a=0;a<D;a++){
            field[i][m][a]+=u[a]*h*c;field[j][m][a]-=u[a]*h*c;
            if(full)for(int b=0;b<D;b++){
              double z=c*((a==b?h:0.)+2*q*u[a]*u[b]);
              jac[i][m][a][b]+=z;jac[j][m][a][b]+=z;
            }
          }
        }
        r=r*y+2*q;q=q*y+h;h*=y;
    }
    for(int a=0;a<D;a++){G[i*D+a]+=2*d1*u[a];G[j*D+a]-=2*d1*u[a];}
    if(full)trace+=4*D*d1+8*t*d2;
 }
 // For distinct neighbors only the center contributes the cross derivative.
 if(full)for(int i=0;i<n;i++)for(int k=0;k<B;k++)for(int m=0;m<B;m++){
    double z=0.;
    for(int a=0;a<D;a++)for(int b=0;b<D;b++)z+=jac[i][k][a][b]*jac[i][m][a][b];
    trace+=2*A[k][m]*z;
 }
 for(int l=0;l<count;l++){
    auto&e=edges[l];int i=e.i,j=e.j;double t=e.t,delta[D]={};
    for(int k=0;k<B;k++){
       double V[D]={};
       for(int m=0;m<B;m++){
          for(int a=0;a<D;a++)V[a]+=A[k][m]*(field[i][m][a]-field[j][m][a]-2*e.w[m]*e.u[a]);
          if(full)trace-=4*A[k][m]*(D*e.w[k]*e.w[m]+4*t*e.q[k]*(e.w[m]+t*e.q[m]));
       }
       double c=0;for(int a=0;a<D;a++)c+=V[a]*e.u[a];
       v+=e.w[k]*c;
       for(int a=0;a<D;a++)delta[a]+=2*e.w[k]*V[a]+4*c*e.q[k]*e.u[a];
       if(full)trace+=4*c*((2*D+4)*e.q[k]+4*t*e.r[k]);
    }
    for(int a=0;a<D;a++){G[i*D+a]+=delta[a];G[j*D+a]-=delta[a];}
 }
 double scale=p[21],w=v/scale,den=1/sqrt(1+w*w),u=w*den;
 double z=asinh(w),q=1,r=0;
 if(p[22]>=1){z+=u*u*u/6;q+=.5*u*u*den*den;r+=u*(1-2*u*u);}
 if(p[22]>=2){z+=7./40*pow(u,5);q+=.875*pow(u,4)*den*den;r+=.875*pow(u,3)*(4-6*u*u);}
 double first=q*den,second=(r*den*den-u*q)*den*den/scale;
 double norm=0;
 for(int a=0;a<n*D;a++){g[a]+=first*G[a]*inv;norm+=G[a]*G[a];}
 lap+=(first*trace+second*norm)*inv*inv;
 return scale*z;
}
