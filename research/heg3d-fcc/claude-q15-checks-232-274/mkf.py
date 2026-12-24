# builds sjb_lf.cpp from sjb_lu.cpp: Metropolis decisions with the determinants in single precision, repeated in double precision whenever the decision is close
s=open('sjb_lu.cpp').read()
# 1. single precision LU
a=s.index('// blocked right-looking LU'); b=s.index('static double ldet(F&f)'); lu=s[a:b]
f=lu.replace('static double lu(double*A,int n,int ld)','static double luf(float*A,int n,int ld)').replace('alignas(64) double B[8*512];','')
f=f.replace('double*c=A','float*c=A').replace('double mx=std::fabs(c[j]);','float mx=std::fabs(c[j]);').replace('__m512d v=_mm512_set1_pd(mx);int i=j+1;for(;i+8<=n;i+=8)v=_mm512_max_pd(v,_mm512_abs_pd(_mm512_loadu_pd(c+i)));double m2=_mm512_reduce_max_pd(v);','__m512 v=_mm512_set1_ps(mx);int i=j+1;for(;i+16<=n;i+=16)v=_mm512_max_ps(v,_mm512_abs_ps(_mm512_loadu_ps(c+i)));float m2=_mm512_reduce_max_ps(v);')
f=f.replace('double iv=1/c[j]','float iv=1/c[j]').replace('{double*d=A+(size_t)ld*q,f=d[j];','{float*d=A+(size_t)ld*q,f=d[j];').replace('const double*L=A','const float*L=A').replace('double u[8][6]','float u[8][6]').replace('{double*d=A+(size_t)ld*(q+z)+k;','{float*d=A+(size_t)ld*(q+z)+k;').replace('{double t=d[a];','{float t=d[a];')
f=f.replace('{__m512d U;for(int i=0;i<m;i+=16){int r=m-i;__mmask8 m0=r>=8?0xff:(1<<r)-1,m1=r>=16?0xff:r>8?(1<<(r-8))-1:0;__m512d x[6],y[6];double*d=','{__m512 U;for(int i=0;i<m;i+=32){int r=m-i;__mmask16 m0=r>=16?0xffff:(1<<r)-1,m1=r>=32?0xffff:r>16?(1<<(r-16))-1:0;__m512 x[6],y[6];float*d=')
f=f.replace('d+ld*z+8','d+ld*z+16').replace('(size_t)ld*a+i+8','(size_t)ld*a+i+16').replace('__m512d','__m512').replace('_pd(','_ps(').replace('else for(int z=0;z<w;z++){double*d=','else for(int z=0;z<w;z++){float*d=').replace('{const double f=u[a][z],*l=','{const float f=u[a][z],*l=')
import re; left=[l for l in f.splitlines() if 'double' in l]; print('\n'.join(left)[:600])
s=s[:b]+f+s[b:]
# 2. F gets single precision orbitals
s=s.replace('struct F{int n;V X[3],','struct F{int n;std::vector<float> Pf[2],Af;V ph;V X[3],').replace('for(int s=0;s<2;s++)P[s].resize(S.ms[s]*S.ms[s]);A.resize','for(int s=0;s<2;s++){P[s].resize(S.ms[s]*S.ms[s]);Pf[s].resize(S.ms[s]*S.ms[s]);}ph.resize(m+8);Af.resize((m+16)*(m+16)+16);A.resize')
# 3. value and move1 without determinants
a=s.index('  for(int s=0;s<2;s++)for(int i=0;i<S.ms[s];i++){int o=S.off[s]+i;orb('); s=s.replace('static double value(const double*R,F&f){','static double jas(const double*R,F&f){'); a=s.index('  for(int s=0;s<2;s++)for(int i=0;i<S.ms[s];i++){int o=S.off[s]+i;orb('); e=s.index('// one-electron move of electron i to'); old=s[a:e]
new='''  return lg;}
static double det64(F&f){const int n=S.n;const double*yx=f.Y.data(),*yy=yx+n,*yz=yy+n;for(int s=0;s<2;s++)for(int i=0;i<S.ms[s];i++){int o=S.off[s]+i;orb(&f.P[s][(size_t)S.ms[s]*i],yx[o],yy[o],yz[o],S.k[s].data(),S.nks[s]);}return ldet(f);}
static inline void orbf(float*p,double*ph,double yx,double yy,double yz,const double*k,int nk){p[0]=1;const double t=2*M_PI,it=1/t;
  #pragma omp simd
  for(int a=0;a<nk;a++){double f=k[3*a]*yx+k[3*a+1]*yy+k[3*a+2]*yz;ph[a]=f-t*std::nearbyint(f*it);}
  float*c=p+1,*s=p+1+nk;
  #pragma omp simd
  for(int a=0;a<nk;a++){float f=(float)ph[a];c[a]=std::cos(f);s[a]=std::sin(f);}}
static double ldetf(F&f){double lg=0;for(int s=0;s<2;s++){int M=S.ms[s];if(!M)continue;int ld=(M+15)&~15;float*a=f.Af.data();a+=(-(intptr_t)a>>2)&15;for(int j=0;j<M;j++)memcpy(a+(size_t)ld*j,&f.Pf[s][(size_t)M*j],4*M);lg+=luf(a,M,ld);}return lg;}
static double det32(F&f,const F*f0){const int n=S.n;const double*yx=f.Y.data(),*yy=yx+n,*yz=yy+n;for(int s=0;s<2;s++){const int M=S.ms[s];for(int l=0;l<M;l++){int o=S.off[s]+l;float*p=&f.Pf[s][(size_t)M*l];
    if(f0&&yx[o]==f0->Y[o]&&yy[o]==f0->Y[n+o]&&yz[o]==f0->Y[2*n+o])memcpy(p,&f0->Pf[s][(size_t)M*l],4*M);else orbf(p,f.ph.data(),yx[o],yy[o],yz[o],S.k[s].data(),S.nks[s]);}}return ldetf(f);}
static double value(const double*R,F&f){double l=jas(R,f);return l+det64(f);}
'''
s=s[:a]+new+s[e:]
s=s.replace('static double move1(const F&f,F&g,int i,const double*rn){','static double jas1(const F&f,F&g,int i,const double*rn){')
a=s.index('  const double*ox=f.Y.data(),*oy=ox+n'); e=s.index('extern "C" void metro('); 
s=s[:a]+'  return lg;}\nstatic double move1(const F&f,F&g,int i,const double*rn){double l=jas1(f,g,i,rn);return l+det64(g);}\n'+s[e:]
# 4. metro
a=s.index('extern "C" void metro('); e=s.index('extern "C" void logs(')
s=s[:a]+'''// Same chain as with double precision throughout. A decision compares 2 (m - l) with log(u). m and l use single precision determinants; if the two sides
// are closer than MG, both determinants are recomputed in double precision. stat: decisions, recomputed ones, largest |single - double| seen on them.
static const double MG=0.02; static double ST[3]={0,0,0}; extern "C" void mstat(double*o){for(int i=0;i<3;i++){o[i]=ST[i];ST[i]=0;}}
extern "C" void metro(int nw,double*R,double*lp,int nmv,double step,int mode,uint64_t seed,double*acc){const int N=3*S.n,n=S.n;double n0=0,n1=0,mxd=0;
  #pragma omp parallel reduction(+:n0,n1) reduction(max:mxd)
  {ftz();F f0,f1;F*f=&f0,*g=&f1;V x(N);
  #pragma omp for schedule(dynamic,1)
  for(int k=0;k<nw;k++){std::mt19937_64 rng(seed*1000003+k);std::normal_distribution<double> nd;std::uniform_real_distribution<double> ud;double*r=R+(size_t)k*N,jl=jas(r,*f),dl=det32(*f,nullptr),el=0;bool he=false;int a=0,since=0;
    // jl: Jastrow part of the present state; dl, el: its determinants in single and (if he) double precision
    auto decide=[&](double jm,double&dm,double&em,bool&hm){double lu=std::log(ud(rng)),d=2*(jm+dm-jl-dl);hm=false;n0++;if(std::fabs(lu-d)>MG)return lu<d;n1++;em=det64(*g);hm=true;if(!he){el=det64(*f);he=true;mxd=std::max(mxd,std::fabs(el-dl));}mxd=std::max(mxd,std::fabs(em-dm));return lu<2*(jm+em-jl-el);};
    for(int t=0;t<nmv;t++){double jm,dm,em=0;bool hm;if(mode==0){for(int i=0;i<N;i++)x[i]=r[i]+step*nd(rng);for(int i=0;i<N;i+=3)wrap3(&x[i]);jm=jas(x.data(),*g);dm=det32(*g,nullptr);if(decide(jm,dm,em,hm)){memcpy(r,x.data(),8*N);jl=jm;dl=dm;el=em;he=hm;a++;std::swap(f,g);}}
      else{int e=(int)(ud(rng)*n);double q[3];for(int c=0;c<3;c++)q[c]=r[3*e+c]+step*nd(rng);wrap3(q);jm=jas1(*f,*g,e,q);dm=det32(*g,f);if(decide(jm,dm,em,hm)){memcpy(r+3*e,q,24);jl=jm;dl=dm;el=em;he=hm;a++;std::swap(f,g);if(++since==100){jl=jas(r,*f);dl=det32(*f,nullptr);he=false;since=0;}}}}
    lp[k]=value(r,*f);acc[k]=a/(double)nmv;}}
  ST[0]+=n0;ST[1]+=n1;ST[2]=std::max(ST[2],mxd);}
'''+s[e:]
open('sjb_lf.cpp','w').write(s)
