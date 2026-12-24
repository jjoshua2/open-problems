// ---- value-only kernels for the verifier's Metropolis moves (same function as core, no derivatives)
#define DIST(a,b,c) if(fcc){a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);double u_=std::fabs(a),v_=std::fabs(b),w_=std::fabs(c),mn=std::min(u_,std::min(v_,w_)),on=(u_+v_+w_-mn>hf)?hf:0.;a-=std::copysign(u_>mn?on:0.,a);b-=std::copysign(v_>mn?on:0.,b);c-=std::copysign(w_>mn?on:0.,c);}else{a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);}
#define POLY9(c,x) (c[0]+x*(c[1]+x*(c[2]+x*(c[3]+x*(c[4]+x*(c[5]+x*(c[6]+x*(c[7]+x*c[8]))))))))
#define POLY8(c,x) (c[0]+x*(c[1]+x*(c[2]+x*(c[3]+x*(c[4]+x*(c[5]+x*(c[6]+x*c[7])))))))
struct F{int n;V X[3],Y,Vc,P[2],A,co,si,Gc,Gs;double u2,C[2][256],Q[2][256];std::vector<I> pv;std::vector<char> ch;
  F(){n=S.n;for(auto&v:X)v.resize(n+8);Y.resize(3*n+8);Vc.resize(NC*3*n+8);int m=std::max(S.ms[0],S.ms[1]);for(int s=0;s<2;s++)P[s].resize(S.ms[s]*S.ms[s]);A.resize((m+8)*(m+8)+8);pv.resize(m);co.resize(std::max(n,S.nG));si.resize(std::max(n,S.nG));ch.resize(n);}};
static inline void orb(double*p,double yx,double yy,double yz,const double*k,int nk){p[0]=1;
  #pragma omp simd
  for(int a=0;a<nk;a++){double f=k[3*a]*yx+k[3*a+1]*yy+k[3*a+2]*yz;p[1+a]=std::cos(f);p[1+nk+a]=std::sin(f);}}
// blocked right-looking LU with partial pivoting, column-major, lda multiple of 8; returns log|det|
static double lu(double*A,int n,int ld){
  const int nb=8;double lg=0,pr=1;alignas(64) double B[8*512];
  for(int k=0;k<n;k+=nb){int b=std::min(nb,n-k);int pv[8];
    for(int j=k;j<k+b;j++){double*c=A+(size_t)ld*j;int p=j;double mx=std::fabs(c[j]);{__m512d v=_mm512_set1_pd(mx);int i=j+1;for(;i+8<=n;i+=8)v=_mm512_max_pd(v,_mm512_abs_pd(_mm512_loadu_pd(c+i)));double m2=_mm512_reduce_max_pd(v);for(;i<n;i++)m2=std::max(m2,std::fabs(c[i]));if(m2>mx){p=j+1;while(p<n-1&&std::fabs(c[p])!=m2)p++;mx=m2;}}
      if(p!=j)for(int q=k;q<k+b;q++)std::swap(A[j+(size_t)ld*q],A[p+(size_t)ld*q]);
      pv[j-k]=p;pr*=mx;if((j&7)==7){lg+=std::log(pr);pr=1;}
      double iv=1/c[j];
      #pragma omp simd
      for(int i=j+1;i<n;i++)c[i]*=iv;
      for(int q=j+1;q<k+b;q++){double*d=A+(size_t)ld*q,f=d[j];
        #pragma omp simd
        for(int i=j+1;i<n;i++)d[i]-=f*c[i];}}
    int k2=k+b;if(k2>=n)break; int m=n-k2;
    // triangular solve for U12 and update, 4 columns at a time
    const double*L=A+(size_t)ld*k+k2;
    for(int q=k2;q<n;q+=6){int w=std::min(6,n-q);double u[8][6];for(int z=0;z<w;z++){double*d=A+(size_t)ld*(q+z)+k;for(int a=0;a<b;a++)std::swap(d[a],d[pv[a]-k]);for(int a=0;a<b;a++){double t=d[a];for(int e=0;e<a;e++)t-=A[k+a+(size_t)ld*(k+e)]*u[e][z];u[a][z]=t;d[a]=t;}}
      if(w==6&&b==8){__m512d U;for(int i=0;i<m;i+=16){int r=m-i;__mmask8 m0=r>=8?0xff:(1<<r)-1,m1=r>=16?0xff:r>8?(1<<(r-8))-1:0;__m512d x[6],y[6];double*d=A+(size_t)ld*q+k2+i;
          #pragma GCC unroll 6
          for(int z=0;z<6;z++){x[z]=_mm512_maskz_loadu_pd(m0,d+ld*z);y[z]=_mm512_maskz_loadu_pd(m1,d+ld*z+8);}
          #pragma GCC unroll 8
          for(int a=0;a<8;a++){__m512d l0=_mm512_maskz_loadu_pd(m0,L+(size_t)ld*a+i),l1=_mm512_maskz_loadu_pd(m1,L+(size_t)ld*a+i+8);
            #pragma GCC unroll 6
            for(int z=0;z<6;z++){U=_mm512_set1_pd(u[a][z]);x[z]=_mm512_fnmadd_pd(l0,U,x[z]);y[z]=_mm512_fnmadd_pd(l1,U,y[z]);}}
          #pragma GCC unroll 6
          for(int z=0;z<6;z++){_mm512_mask_storeu_pd(d+ld*z,m0,x[z]);_mm512_mask_storeu_pd(d+ld*z+8,m1,y[z]);}}}
      else for(int z=0;z<w;z++){double*d=A+(size_t)ld*(q+z)+k2;for(int a=0;a<b;a++){const double f=u[a][z],*l=L+(size_t)ld*a;
          #pragma omp simd
          for(int i=0;i<m;i++)d[i]-=f*l[i];}}}}
  return lg+std::log(pr);}
static double ldet(F&f){double lg=0;for(int s=0;s<2;s++){int M=S.ms[s];if(!M)continue;int ld=(M+7)&~7;double*a=f.A.data();a+=(-(intptr_t)a>>3)&7;for(int j=0;j<M;j++)memcpy(a+(size_t)ld*j,&f.P[s][(size_t)M*j],8*M);lg+=lu(a,M,ld);}return lg;}
static double tri3(const V&Vc,int n){double f=0;const double*v=Vc.data();for(int a=0;a<3;a++)for(int c=0;c<NC;c++){const double*vc=v+(c*3+a)*n;for(int d=0;d<=c;d++){double t=S.T[c][d]*(c==d?1:2);if(t==0)continue;const double*vd=v+(d*3+a)*n;double q=0;
  #pragma omp simd reduction(+:q)
  for(int i=0;i<n;i++)q+=vc[i]*vd[i];
  f+=t*q;}}return f;}
static double shells(const double C[2][256],const double Q[2][256]){double lg=0;for(int k=0;k<S.nG;k++){double Ct=C[0][k]+C[1][k],Qt=Q[0][k]+Q[1][k],Cs=C[0][k]-C[1][k],Qs=Q[0][k]-Q[1][k];lg+=S.pc[S.sh[k]]*(Ct*Ct+Qt*Qt-S.n)+S.ps[S.sh[k]]*(Cs*Cs+Qs*Qs-S.n);}return lg;}
static double value(const double*R,F&f){
  const int n=S.n,m=S.m;const double L=S.ac,iL=1/L,Lc=S.Lc,iLc=1/Lc,hf=.5*L;const bool fcc=S.type==1,tri=S.tri;double*X=f.X[0].data(),*Y=f.X[1].data(),*Z=f.X[2].data(),*yx=f.Y.data(),*yy=yx+n,*yz=yy+n;
  for(int i=0;i<n;i++){yx[i]=X[i]=R[3*i];yy[i]=Y[i]=R[3*i+1];yz[i]=Z[i]=R[3*i+2];}memset(f.Vc.data(),0,8*f.Vc.size());double u2=0;
  for(int i=1;i<n;i++)for(int s=0;s<2;s++){int j0=(s==0&&i>=m)?m:0,j1=s==0?i:(i>=m?m:0);if(j1<=j0)continue;const int je=j0+((j1-j0+7)&~7);const double*cu=S.cu[s],*ce=S.ce[s];const double xi=X[i],yi=Y[i],zi=Z[i];double*v=&f.Vc[NB*s*3*n];double bx=0,by=0,bz=0;
    double c0=0,c1=0,c2=0,c3=0,c4=0,c5=0,c6=0,c7=0,c8=0,c9=0,c10=0,c11=0;double*v0=v,*v1=v+n,*v2=v+2*n,*v3=v+3*n,*v4=v+4*n,*v5=v+5*n,*v6=v+6*n,*v7=v+7*n,*v8=v+8*n,*v9=v+9*n,*v10=v+10*n,*v11=v+11*n;
    #pragma omp simd reduction(+:u2,bx,by,bz,c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11)
    for(int j=j0;j<je;j++){double a=xi-X[j],b=yi-Y[j],c=zi-Z[j];DIST(a,b,c)double x=std::sqrt(a*a+b*b+c*c)*iLc;x=x<1?x:1.;double q=j<j1?x-1:0.,q3=q*q*q,e=q3*POLY8(ce,x);u2+=q3*POLY9(cu,x);double t;
      t=e*a;bx+=t;yx[j]-=t;t=e*b;by+=t;yy[j]-=t;t=e*c;bz+=t;yz[j]-=t;
      double f0=q3,f1=f0*x,f2=f1*x,f3=f2*x;
      t=f0*a;c0+=t;v0[j]-=t;t=f0*b;c1+=t;v1[j]-=t;t=f0*c;c2+=t;v2[j]-=t;t=f1*a;c3+=t;v3[j]-=t;t=f1*b;c4+=t;v4[j]-=t;t=f1*c;c5+=t;v5[j]-=t;
      t=f2*a;c6+=t;v6[j]-=t;t=f2*b;c7+=t;v7[j]-=t;t=f2*c;c8+=t;v8[j]-=t;t=f3*a;c9+=t;v9[j]-=t;t=f3*b;c10+=t;v10[j]-=t;t=f3*c;c11+=t;v11[j]-=t;}
    yx[i]+=bx;yy[i]+=by;yz[i]+=bz;v0[i]+=c0;v1[i]+=c1;v2[i]+=c2;v3[i]+=c3;v4[i]+=c4;v5[i]+=c5;v6[i]+=c6;v7[i]+=c7;v8[i]+=c8;v9[i]+=c9;v10[i]+=c10;v11[i]+=c11;}
  f.u2=u2;double lg=u2;
  for(int k=0;k<S.nG;k++){double kx=S.G[3*k],ky=S.G[3*k+1],kz=S.G[3*k+2];double*c=f.co.data(),*s=f.si.data();
    #pragma omp simd
    for(int i=0;i<n;i++){double p=kx*X[i]+ky*Y[i]+kz*Z[i];c[i]=std::cos(p);s[i]=std::sin(p);}
    double a=0,b=0,c2=0,d=0;for(int i=0;i<m;i++){a+=c[i];b+=s[i];}for(int i=m;i<n;i++){c2+=c[i];d+=s[i];}f.C[0][k]=a;f.C[1][k]=c2;f.Q[0][k]=b;f.Q[1][k]=d;}
  lg+=shells(f.C,f.Q);if(tri)lg+=tri3(f.Vc,n);
  for(int s=0;s<2;s++)for(int i=0;i<S.ms[s];i++){int o=S.off[s]+i;orb(&f.P[s][(size_t)S.ms[s]*i],yx[o],yy[o],yz[o],S.k[s].data(),S.nks[s]);}
  return lg+ldet(f);}
// one-electron move of electron i to (xn,yn,zn): fills g from f, returns the new log|psi|
static double move1(const F&f,F&g,int i,const double*rn){
  const int n=S.n,m=S.m;const double L=S.ac,iL=1/L,iLc=1/S.Lc,hf=.5*L;const bool fcc=S.type==1,tri=S.tri;for(int a=0;a<3;a++)memcpy(g.X[a].data(),f.X[a].data(),8*n);memcpy(g.Vc.data(),f.Vc.data(),8*f.Vc.size());memcpy(g.Y.data(),f.Y.data(),24*n);
  const double*X=f.X[0].data(),*Y=f.X[1].data(),*Z=f.X[2].data();double*yx=g.Y.data(),*yy=yx+n,*yz=yy+n;const double xo=X[i],yo=Y[i],zo=Z[i],xn=rn[0],yn=rn[1],zn=rn[2];double u2=f.u2,Yi[3]={xn,yn,zn},Vi[2][12];char*ch=g.ch.data();
  for(int s=0;s<2;s++){int t_=(i<m)==(s==0)?0:1,j0=t_?m:0,mc=S.ms[t_];const double*cu=S.cu[s],*ce=S.ce[s];double*v=&g.Vc[NB*s*3*n];double bx=0,by=0,bz=0,c0=0,c1=0,c2=0,c3=0,c4=0,c5=0,c6=0,c7=0,c8=0,c9=0,c10=0,c11=0;double*v0=v,*v1=v+n,*v2=v+2*n,*v3=v+3*n,*v4=v+4*n,*v5=v+5*n,*v6=v+6*n,*v7=v+7*n,*v8=v+8*n,*v9=v+9*n,*v10=v+10*n,*v11=v+11*n;
    #pragma omp simd reduction(+:u2,bx,by,bz,c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11)
    for(int j=j0;j<j0+mc;j++){double on=j==i?0.:1.;double a=xn-X[j],b=yn-Y[j],c=zn-Z[j];DIST(a,b,c)double x=std::sqrt(a*a+b*b+c*c)*iLc;x=x<1?x:1.;double q=x-1,q3=on*q*q*q,e=q3*POLY8(ce,x);
      double a_=xo-X[j],b_=yo-Y[j],c_=zo-Z[j];DIST(a_,b_,c_)double x_=std::sqrt(a_*a_+b_*b_+c_*c_)*iLc;x_=x_<1?x_:1.;double p=x_-1,p3=on*p*p*p,e_=p3*POLY8(ce,x_);u2+=q3*POLY9(cu,x)-p3*POLY9(cu,x_);double t;
      t=e*a;bx+=t;yx[j]+=e_*a_-t;t=e*b;by+=t;yy[j]+=e_*b_-t;t=e*c;bz+=t;yz[j]+=e_*c_-t;
      double f0=q3,f1=f0*x,f2=f1*x,f3=f2*x,h0=p3,h1=h0*x_,h2=h1*x_,h3=h2*x_;
      t=f0*a;c0+=t;v0[j]+=h0*a_-t;t=f0*b;c1+=t;v1[j]+=h0*b_-t;t=f0*c;c2+=t;v2[j]+=h0*c_-t;t=f1*a;c3+=t;v3[j]+=h1*a_-t;t=f1*b;c4+=t;v4[j]+=h1*b_-t;t=f1*c;c5+=t;v5[j]+=h1*c_-t;
      t=f2*a;c6+=t;v6[j]+=h2*a_-t;t=f2*b;c7+=t;v7[j]+=h2*b_-t;t=f2*c;c8+=t;v8[j]+=h2*c_-t;t=f3*a;c9+=t;v9[j]+=h3*a_-t;t=f3*b;c10+=t;v10[j]+=h3*b_-t;t=f3*c;c11+=t;v11[j]+=h3*c_-t;}
    Yi[0]+=bx;Yi[1]+=by;Yi[2]+=bz;double z[12]={c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11};memcpy(Vi[s],z,sizeof z);}
  yx[i]=Yi[0];yy[i]=Yi[1];yz[i]=Yi[2];for(int s=0;s<2;s++)for(int l=0;l<12;l++)g.Vc[(NB*s*3+l)*n+i]=Vi[s][l];g.X[0][i]=xn;g.X[1][i]=yn;g.X[2][i]=zn;g.u2=u2;double lg=u2;
  int sp=i>=m;double*co=g.co.data(),*si=g.si.data();const double*G=S.G.data();const int nG=S.nG;double*Cn=g.C[sp],*Qn=g.Q[sp];const double*Co=f.C[sp],*Qo=f.Q[sp];memcpy(g.C[1-sp],f.C[1-sp],8*nG);memcpy(g.Q[1-sp],f.Q[1-sp],8*nG);
  #pragma omp simd
  for(int k=0;k<nG;k++){double p=G[3*k]*xn+G[3*k+1]*yn+G[3*k+2]*zn,q=G[3*k]*xo+G[3*k+1]*yo+G[3*k+2]*zo;Cn[k]=Co[k]+std::cos(p)-std::cos(q);Qn[k]=Qo[k]+std::sin(p)-std::sin(q);}
  lg+=shells(g.C,g.Q);if(tri)lg+=tri3(g.Vc,n);
  const double*ox=f.Y.data(),*oy=ox+n,*oz=oy+n;
  for(int s=0;s<2;s++){const int M=S.ms[s];for(int l=0;l<M;l++){int o=S.off[s]+l;double*p=&g.P[s][(size_t)M*l];if(yx[o]==ox[o]&&yy[o]==oy[o]&&yz[o]==oz[o])memcpy(p,&f.P[s][(size_t)M*l],8*M);else orb(p,yx[o],yy[o],yz[o],S.k[s].data(),S.nks[s]);}}
  return lg+ldet(g);}
extern "C" void metro(int nw,double*R,double*lp,int nmv,double step,int mode,uint64_t seed,double*acc){const int N=3*S.n,n=S.n;
  #pragma omp parallel
  {ftz();F f0,f1;F*f=&f0,*g=&f1;V x(N);
  #pragma omp for schedule(dynamic,1)
  for(int k=0;k<nw;k++){std::mt19937_64 rng(seed*1000003+k);std::normal_distribution<double> nd;std::uniform_real_distribution<double> ud;double*r=R+(size_t)k*N,l=value(r,*f);int a=0,since=0;
    for(int t=0;t<nmv;t++){if(mode==0){for(int i=0;i<N;i++)x[i]=r[i]+step*nd(rng);for(int i=0;i<N;i+=3)wrap3(&x[i]);double m=value(x.data(),*g);if(std::log(ud(rng))<2*(m-l)){memcpy(r,x.data(),8*N);l=m;a++;}}
      else{int e=(int)(ud(rng)*n);double q[3];for(int c=0;c<3;c++)q[c]=r[3*e+c]+step*nd(rng);wrap3(q);double m=move1(*f,*g,e,q);if(std::log(ud(rng))<2*(m-l)){memcpy(r+3*e,q,24);l=m;a++;std::swap(f,g);if(++since==100){l=value(r,*f);since=0;}}}}
    lp[k]=mode?value(r,*f):l;acc[k]=a/(double)nmv;}}}
extern "C" void logs(int nw,const double*R,double*lp){
  #pragma omp parallel
  {ftz();F f;
  #pragma omp for schedule(dynamic,1)
  for(int k=0;k<nw;k++)lp[k]=value(R+(size_t)k*3*S.n,f);}}
extern "C" double drift(const double*R,int nmv,double step,uint64_t seed){ // incremental against fresh value after nmv accepted one-electron moves
  F f0,f1;F*f=&f0,*g=&f1;int N=3*S.n;V r(R,R+N);std::mt19937_64 rng(seed);std::normal_distribution<double> nd;double l=value(r.data(),*f);for(int t=0;t<nmv;t++){int e=rng()%S.n;double q[3];for(int c=0;c<3;c++)q[c]=r[3*e+c]+step*nd(rng);wrap3(q);l=move1(*f,*g,e,q);memcpy(&r[3*e],q,24);std::swap(f,g);}return l-value(r.data(),f0);}
