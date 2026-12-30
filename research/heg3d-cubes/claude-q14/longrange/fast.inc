#include "lu.inc"
// log|psi| only, for the Metropolis sampler: each pair once, and O(N) pair updates for one-electron moves
struct Q{V p[3],B[3],Vc; double u; V C[2],D[2],cg,sg; }; // positions, displacement fields, three-body fields, pair sum, shell sums (cos,sin) per spin
static const double*Xk(const Q&q,int a){return q.p[a].data();}
// adds sg * (contributions of electron i with all j in [j0,j1)) to u, fields of i and (opposite) of j
static inline void pairrow(Q&q,int i,int j0,int j1,double sg){const int n=S.n,m=S.m;const double L=S.L,iL=1/L,iLc=1/S.Lc;double*X=q.p[0].data(),*Y=q.p[1].data(),*Z=q.p[2].data();const double xi=X[i],yi=Y[i],zi=Z[i];
  for(int s2=0;s2<2;s2++){int a=std::max(j0,s2*m),b=std::min(j1,(s2+1)*m);if(a>=b)continue;int s=((i<m?0:1)==s2)?0:1;const double*cu=S.cu[s],*ce=S.ce[s];double*bx=q.B[0].data(),*by=q.B[1].data(),*bz=q.B[2].data(),*v=&q.Vc[NB*s*3*n];
    double *v0=v,*v1=v+n,*v2=v+2*n,*v3=v+3*n,*v4=v+4*n,*v5=v+5*n,*v6=v+6*n,*v7=v+7*n,*v8=v+8*n,*v9=v+9*n,*va=v+10*n,*vb=v+11*n;double su=0,sx=0,sy=0,sz=0,t0=0,t1=0,t2=0,t3=0,t4=0,t5=0,t6=0,t7=0,t8=0,t9=0,ta=0,tb=0;
    #pragma omp simd reduction(+:su,sx,sy,sz,t0,t1,t2,t3,t4,t5,t6,t7,t8,t9,ta,tb)
    for(int j=a;j<b;j++){double dx=xi-X[j],dy=yi-Y[j],dz=zi-Z[j];dx-=L*std::nearbyint(dx*iL);dy-=L*std::nearbyint(dy*iL);dz-=L*std::nearbyint(dz*iL);double x=std::sqrt(dx*dx+dy*dy+dz*dz)*iLc,w=x<1?x-1:0.,f=sg*w*w*w,u=cu[8],e=ce[7];
      u=u*x+cu[7];u=u*x+cu[6];u=u*x+cu[5];u=u*x+cu[4];u=u*x+cu[3];u=u*x+cu[2];u=u*x+cu[1];u=u*x+cu[0];e=e*x+ce[6];e=e*x+ce[5];e=e*x+ce[4];e=e*x+ce[3];e=e*x+ce[2];e=e*x+ce[1];e=e*x+ce[0];
      su+=f*u;e*=f;double ex=e*dx,ey=e*dy,ez=e*dz,g0=f*dx,g1=f*dy,g2=f*dz;sx+=ex;sy+=ey;sz+=ez;bx[j]-=ex;by[j]-=ey;bz[j]-=ez;
      t0+=g0;t1+=g1;t2+=g2;v0[j]-=g0;v1[j]-=g1;v2[j]-=g2;g0*=x;g1*=x;g2*=x;t3+=g0;t4+=g1;t5+=g2;v3[j]-=g0;v4[j]-=g1;v5[j]-=g2;g0*=x;g1*=x;g2*=x;t6+=g0;t7+=g1;t8+=g2;v6[j]-=g0;v7[j]-=g1;v8[j]-=g2;g0*=x;g1*=x;g2*=x;t9+=g0;ta+=g1;tb+=g2;v9[j]-=g0;va[j]-=g1;vb[j]-=g2;}
    q.u+=su;bx[i]+=sx;by[i]+=sy;bz[i]+=sz;v0[i]+=t0;v1[i]+=t1;v2[i]+=t2;v3[i]+=t3;v4[i]+=t4;v5[i]+=t5;v6[i]+=t6;v7[i]+=t7;v8[i]+=t8;v9[i]+=t9;va[i]+=ta;vb[i]+=tb;}}
static void shell(Q&q,int i0,int i1,double sg){for(int i=i0;i<i1;i++){int s=i<S.m?0:1;double*C=q.C[s].data(),*D=q.D[s].data(),x=q.p[0][i],y=q.p[1][i],z=q.p[2][i];const double*G=S.G.data();int nG=S.nG;double*cg=&q.cg[(size_t)i*nG],*sn=&q.sg[(size_t)i*nG];
  #pragma omp simd
  for(int k=0;k<nG;k++){double p=G[3*k]*x+G[3*k+1]*y+G[3*k+2]*z;double cc=std::cos(p),ss=std::sin(p);C[k]+=sg*cc;D[k]+=sg*ss;cg[k]=cc;sn[k]=ss;}}}
static void qinit(Q&q,const double*R){const int n=S.n;for(int a=0;a<3;a++){q.p[a].resize(n);q.B[a].assign(n,0.);for(int i=0;i<n;i++)q.p[a][i]=R[3*i+a];}q.Vc.assign(NC*3*n,0.);q.u=0;for(int s=0;s<2;s++){q.C[s].assign(S.nG,0.);q.D[s].assign(S.nG,0.);}q.cg.resize((size_t)n*S.nG);q.sg.resize((size_t)n*S.nG);for(int i=1;i<n;i++)pairrow(q,i,0,i,1.);shell(q,0,n,1.);}
static double qlog(const Q&q,V&A,std::vector<I>&pv){const int n=S.n,m=S.m,nk=S.nk;double l=q.u;
  for(int k=0;k<S.nG;k++){double a=q.C[0][k]+q.C[1][k],b=q.D[0][k]+q.D[1][k],c=q.C[0][k]-q.C[1][k],d=q.D[0][k]-q.D[1][k];int s=S.sh[k];l+=S.pc[s]*(a*a+b*b-n)+S.ps[s]*(c*c+d*d-n);}
  if(S.tri){static thread_local V w3;w3.assign(n,0.);double*w=w3.data();for(int c=0;c<NC;c++)for(int d=c;d<NC;d++){double t=S.T[c][d]*(c==d?1:2);if(t==0)continue;const double*a=&q.Vc[c*3*n],*b=&q.Vc[d*3*n];
    #pragma omp simd
    for(int i=0;i<n;i++)w[i]+=t*(a[i]*b[i]+a[n+i]*b[n+i]+a[2*n+i]*b[2*n+i]);}
    const double cp=S.cap,ic=1/cp;double z=0;
    #pragma omp simd reduction(+:z)
    for(int i=0;i<n;i++)z+=std::tanh(w[i]*ic);
    l+=cp*z;}
  A.resize(m*m);for(int s=0;s<2;s++){ // columns = orbitals
    double y[3][256];for(int a=0;a<3;a++)for(int i=0;i<m;i++)y[a][i]=q.p[a][s*m+i]+q.B[a][s*m+i];for(int i=0;i<m;i++)A[i]=1;
    if(S.pb){const int nG=S.nG;V ca(nG),sa(nG);double z=s?-1:1;for(int k=0;k<nG;k++){double bc=S.bc[S.sh[k]],bs=S.bs[S.sh[k]];ca[k]=bc*(q.C[0][k]+q.C[1][k])+z*bs*(q.C[0][k]-q.C[1][k]);sa[k]=bc*(q.D[0][k]+q.D[1][k])+z*bs*(q.D[0][k]-q.D[1][k]);}
      const double*G=S.G.data();for(int i=0;i<m;i++){const double*c=&q.cg[(size_t)(s*m+i)*nG],*e=&q.sg[(size_t)(s*m+i)*nG];double u=0,v=0,w=0;
        #pragma omp simd reduction(+:u,v,w)
        for(int k=0;k<nG;k++){double t=e[k]*ca[k]-c[k]*sa[k];u+=G[3*k]*t;v+=G[3*k+1]*t;w+=G[3*k+2]*t;}
        y[0][i]+=u;y[1][i]+=v;y[2][i]+=w;}}
    for(int a=0;a<nk;a++){const double*k=&S.k[3*a];double*c=&A[(size_t)m*(1+a)],*d=&A[(size_t)m*(1+nk+a)],k0=k[0],k1=k[1],k2=k[2];
      #pragma omp simd
      for(int i=0;i<m;i++){double p=k0*y[0][i]+k1*y[1][i]+k2*y[2][i];c[i]=std::cos(p);d[i]=std::sin(p);}}
    l+=logdet(A.data(),m);}
  return l;}
extern "C" void metro(int nw,double*R,double*lp,int nmv,double step,int mode,uint64_t seed,double*acc){const int n=S.n,N=3*n;
  #pragma omp parallel
  {ftz();V A,x(N);std::vector<I> pv;Q q,o;
  #pragma omp for schedule(dynamic,1)
  for(int k=0;k<nw;k++){std::mt19937_64 rng(seed*1000003+k);std::normal_distribution<double> nd;std::uniform_real_distribution<double> ud;double*r=R+(size_t)k*N;qinit(q,r);double l=qlog(q,A,pv);int a=0;
    for(int t=0;t<nmv;t++){double m;int e=0;
      if(mode==0){for(int i=0;i<N;i++){double z=r[i]+step*nd(rng);x[i]=z-S.L*std::floor(z/S.L);}qinit(q,x.data());m=qlog(q,A,pv);if(std::log(ud(rng))<2*(m-l)){memcpy(r,x.data(),8*N);l=m;a++;}}
      else{o=q;e=(int)(ud(rng)*n);pairrow(q,e,0,e,-1.);pairrow(q,e,e+1,n,-1.);shell(q,e,e+1,-1.);double z[3];for(int c=0;c<3;c++){z[c]=r[3*e+c]+step*nd(rng);z[c]-=S.L*std::floor(z[c]/S.L);q.p[c][e]=z[c];}
        pairrow(q,e,0,e,1.);pairrow(q,e,e+1,n,1.);shell(q,e,e+1,1.);m=qlog(q,A,pv);if(std::log(ud(rng))<2*(m-l)){for(int c=0;c<3;c++)r[3*e+c]=z[c];l=m;a++;}else std::swap(q,o);}}
    if(mode==1){qinit(q,r);l=qlog(q,A,pv);}lp[k]=l;acc[k]=a/(double)nmv;}}}
