// Balanced closed shells. Coordinates measured in units of rs.
#include "../wave/fast.cpp"
constexpr int U=13, Ld=52, NP=17;
template<int D> struct Node:Value<D>{
 using Value<D>::Value;
 // Return log magnitude, sign, log Laplacian and log gradient.
 template<bool trace> double det(const double*x,const double*c,double*out)const{
  int m=this->u,n=2*m,h=n*D;
  double L=this->L,k=this->k,rc=this->rc;
  double y[Ld],A[Ld][Ld],B[Ld];
  copy(x,x+h,y);
  if constexpr(trace){fill(B,B+h,0.);for(int a=0;a<h;a++){fill(A[a],A[a]+h,0.);A[a][a]=1;}}
  double widths[]={.48,.68,.95,1.35};
  // With the second field evaluated on the original coordinates of
  // the determinant, the total displacement is affine in the coefficients.
  const double *trial=c;
  double zero[NP]={};
  bool nested=trial[10]||trial[11]||trial[12]||trial[13];
#ifdef CASCADE
  nested=false;
  for(int stage=0;stage<2;stage++){
#else
  for(int stage=0;stage<(nested?3:1);stage++){
#endif
   bool it=stage==1;
   c=nested&&stage==0?zero:trial;
   if(it&&!c[10]&&!c[11]&&!c[12]&&!c[13])continue;
   double old[Ld],J[Ld][Ld],b[Ld];
   if(it){
    copy(y,y+h,old);
    if constexpr(trace){copy(B,B+h,b);for(int j=0;j<h;j++)copy(A[j],A[j]+h,J[j]);}
   }
   const double*pos=it?old:x;
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    int spin=(i<m)!=(j<m),I=i*D,T=j*D;
    double d[D],s[D],f[D],l[D],t=0,r2=0;
    for(int a=0;a<D;a++){
     double r=pos[I+a]-pos[T+a];d[a]=r-L*nearbyint(r/L);r2+=sq(d[a]);
     double sn=sin(k*r),cs=cos(k*r),v=1-cs,p=1+v/3+2*v*v/15,q=1./3+4*v/15;
     t+=v*(1+v/6+2*v*v/45)/(k*k);s[a]=sn*p/k;
     f[a]=cs*p+sn*sn*q;l[a]=k*sn*(-p+3*cs*q+sn*sn*4/15);
    }
    if(!it&&r2<rc*rc){
     double r=sqrt(r2),z=r-rc,P=0,Q=0,R=0;
     for(int a=7;a>=0;a--){R=R*r+2*Q;Q=Q*r+P;P=P*r+this->f[spin][1][a]*((stage==0)+c[spin]);}
     R=z*(6*P+z*(6*Q+z*R));Q=z*z*(3*P+z*Q)/r;P*=z*z*z;
     for(int a=0;a<D;a++){
      y[I+a]+=P*d[a];y[T+a]-=P*d[a];
      if constexpr(trace){
       double u=2*(R+(D+1)*Q)*d[a];B[I+a]+=u;B[T+a]-=u;
       for(int e=0;e<D;e++){
        double w=(a==e?P:0)+Q*d[a]*d[e];
        A[I+a][I+e]+=w;A[I+a][T+e]-=w;A[T+a][I+e]-=w;A[T+a][T+e]+=w;
       }
      }
     }
    }
    double g=0,dg=0,ddg=0;
    for(int a=0;a<(it?2:4);a++){
     double w=c[(it?10:2)+2*a+spin];if(!w)continue;
     double z=-1/sq(widths[a+it]),p=w*exp(z*t);
     g+=p;dg+=p*z;ddg+=p*z*z;
    }
    if(!g&&!dg&&!ddg)continue;
    double W[D][D],ds[D]={},tr=0,ss=0;
    if constexpr(trace)for(int a=0;a<D;a++)for(int e=0;e<D;e++){
      double z=0;if(it){for(int q=0;q<h;q++)z+=(J[I+a][q]-J[T+a][q])*(J[I+e][q]-J[T+e][q]);}
      else z=a==e?2:0;
      W[a][e]=z;ds[a]+=z*s[e];ss+=s[a]*s[e]*z;if(a==e)tr+=f[a]*z;
    }
    for(int a=0;a<D;a++){
     y[I+a]+=g*s[a];y[T+a]-=g*s[a];
     if constexpr(trace){
      double lap=(ddg*ss+dg*tr)*s[a]+2*dg*f[a]*ds[a]+g*l[a]*W[a][a];
      for(int e=0;e<D;e++){
       double w=dg*s[a]*s[e]+(a==e?g*f[a]:0);
       if(it){
        lap+=w*(b[I+e]-b[T+e]);
        for(int q=0;q<h;q++){double p=w*(J[I+e][q]-J[T+e][q]);A[I+a][q]+=p;A[T+a][q]-=p;}
       }else{A[I+a][I+e]+=w;A[I+a][T+e]-=w;A[T+a][I+e]-=w;A[T+a][T+e]+=w;}
      }
      B[I+a]+=lap;B[T+a]-=lap;
     }
    }
   }
  }
  c=trial;
  // Pair matrix 1 + sum_k 2 w_k cos(k.(up-down)).
  double Mx[U][2*U]={},P[U][U][D]={},Q[U][U][D][D]={};
  for(int i=0;i<m;i++){fill(Mx[i],Mx[i]+m,1.);Mx[i][m+i]=1;}
  int last=0,idx=-1;
  for(int a=0;;a++){
   auto &w=this->waves[a];
   double coeff=2;
   if(a>=m/2){
    if(last!=w.m){idx++;last=w.m;}
    if(idx>=3)break;
    coeff=2*c[14+idx];if(!coeff)continue;
   }
   C ph[2*U];
   for(int i=0;i<n;i++){double z=0;for(int e=0;e<D;e++)z+=w.k[e]*y[i*D+e];ph[i]=polar(1.,z);}
   for(int i=0;i<m;i++)for(int j=0;j<m;j++){
    C z=coeff*ph[i]*conj(ph[m+j]);Mx[i][j]+=z.real();
    if constexpr(trace)for(int b=0;b<D;b++){
     P[i][j][b]-=z.imag()*w.k[b];
     for(int e=0;e<D;e++)Q[i][j][b][e]-=z.real()*w.k[b]*w.k[e];
    }
   }
  }
  double logv=0,sgn=1;
  for(int i=0;i<m;i++){
   int j=i;for(int q=i+1;q<m;q++)if(abs(Mx[q][i])>abs(Mx[j][i]))j=q;
   if(j!=i){sgn=-sgn;swap_ranges(Mx[i]+i,Mx[i]+2*m,Mx[j]+i);}
   double d=Mx[i][i];logv+=log(abs(d));sgn*=copysign(1.,d);
   for(int q=i+1;q<(trace?2*m:m);q++)Mx[i][q]/=d;
   for(int j=trace?0:i+1;j<m;j++)if(i!=j){
    double w=Mx[j][i];for(int q=i+1;q<(trace?2*m:m);q++)Mx[j][q]-=w*Mx[i][q];
   }
  }
  logv-=(m-1)*log(2.);
  if constexpr(trace){
   double R[U][U][D]={},S[U][U][D]={},T[Ld][Ld],lap=0;
   for(int i=0;i<m;i++)for(int j=0;j<m;j++)for(int q=0;q<m;q++)for(int a=0;a<D;a++){
     R[i][j][a]+=P[i][q][a]*Mx[q][j+m];
     S[i][j][a]-=Mx[i][q+m]*P[q][j][a];
   }
   fill(out+3,out+3+h,0.);
   for(int i=0;i<h;i++){
    int j=(i/D)%m;
    double g=i<m*D?R[j][j][i%D]:S[j][j][i%D];
    lap+=g*B[i];for(int a=0;a<h;a++)out[3+a]+=g*A[i][a];
    for(int j=0;j<=i;j++){double z=0;for(int a=0;a<h;a++)z+=A[i][a]*A[j][a];T[i][j]=T[j][i]=z;}
   }
   int off=m*D;
   for(int i=0;i<m;i++)for(int j=0;j<m;j++)for(int a=0;a<D;a++)for(int b=0;b<D;b++){
    int p=i*D+a,q=j*D+b;
    double u=0;for(int l=0;l<m;l++)u+=R[i][l][a]*P[l][j][b];
    lap-=R[i][j][a]*R[j][i][b]*T[p][q]+S[j][i][a]*S[i][j][b]*T[p+off][q+off];
    lap+=Mx[j][i+m]*(2*u*T[p][q+off]+Q[i][j][a][b]*(T[p][i*D+b]+T[off+j*D+a][off+q]-2*T[p][off+q]));
   }
   out[0]=logv;out[1]=sgn;out[2]=lap;
  }
  return logv;
 }
};
template<int D>void runnode(int n,double r,double*p,int m,double*x,int count,double*c,double*z){
 Node<D> g(n,n/2,r,p);
 #pragma omp parallel for
 for(int i=0;i<m;i++)for(int j=0;j<count;j++)g.template det<true>(x+i*n*D,c+j*NP,z+(i*count+j)*(3+n*D));
}
extern "C" void nodes(int n,double r,double*p,int m,double*x,int count,double*c,double*z){
 (n==14?runnode<3>:runnode<2>)(n,r,p,m,x,count,c,z);
}
