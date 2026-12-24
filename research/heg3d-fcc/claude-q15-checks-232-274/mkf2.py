# sjb_lf2.cpp = sjb_lf.cpp with the row-stored LU (lu2.h). Only the determinants use single precision: pair sums in single precision (jasf, unused) shift log|psi| by up to 0.1, too much
s=open('sjb_lf.cpp').read(); h=open('lu2.h').read()
a=s.index('// blocked right-looking LU'); b=s.index('static double ldet(F&f)'); s=s[:a]+h+s[b:]
# both determinants on the new LU; P is stored electron by electron, which are the rows here
a=s.index('static double ldet(F&f)'); b=s.index('static double tri3('); s=s[:a]+'''static double ldet(F&f){double lg=0;for(int s=0;s<2;s++){int M=S.ms[s];if(!M)continue;int ld=((M+15)&~15)+16;double*a=f.A.data();a+=(-(intptr_t)a>>3)&7;for(int j=0;j<M;j++)memcpy(a+(size_t)ld*j,&f.P[s][(size_t)M*j],8*M);lg+=lur<double,8>(a,M,ld);}return lg;}
'''+s[b:]
a=s.index('static double ldetf(F&f)'); b=s.index('static double det32('); s=s[:a]+'''static double ldetf(F&f){double lg=0;for(int s=0;s<2;s++){int M=S.ms[s];if(!M)continue;int ld=((M+15)&~15)+16;float*a=f.Af.data();a+=(-(intptr_t)a>>2)&15;for(int j=0;j<M;j++)memcpy(a+(size_t)ld*j,&f.Pf[s][(size_t)M*j],4*M);lg+=lur<float,8>(a,M,ld);}return lg;}
'''+s[b:]
s=s.replace('A.resize((m+8)*(m+8)+8)','A.resize((m+32)*(m+1)+16)').replace('Af.resize((m+16)*(m+16)+16)','Af.resize((m+32)*(m+1)+32);XF.resize(3*n+48);YF.resize(3*n+48);VF.resize(NC*3*n+48);CF.resize(2*n+48)')
s=s.replace('std::vector<float> Pf[2],Af;','std::vector<float> Pf[2],Af,XF,YF,VF,CF;')
# single precision Jastrow from jas()
a=s.index('static double jas(const double*R,F&f){'); b=s.index('static double det64(F&f)'); j=s[a:b]
i0=j.index('  for(int i=1;i<n;i++)for(int s=0;s<2;s++)'); i1=j.index('  f.u2=u2;'); pair=j[i0:i1]
import re
pf=re.sub(r'\bdouble\b','float',pair).replace('&f.Vc[NB*s*3*n]','&VV[NB*s*3*n]').replace('&~7','&~15').replace('+7)','+15)').replace('S.cu[s]','cuf[s]').replace('S.ce[s]','cef[s]').replace('x-1:0.','x-1:0.f').replace('?x:1.;','?x:1.f;').replace('DIST(','DISTF(')
s=s.replace('#define POLY9','#define DISTF(a,b,c) if(fcc){a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);float u_=std::fabs(a),v_=std::fabs(b),w_=std::fabs(c),mn=std::min(u_,std::min(v_,w_)),on=(u_+v_+w_-mn>hf)?hf:0.f;a-=std::copysign(u_>mn?on:0.f,a);b-=std::copysign(v_>mn?on:0.f,b);c-=std::copysign(w_>mn?on:0.f,c);}else{a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);}\n#define POLY9',1)
t3=s[s.index('static double tri3('):s.index('static double shells(')]
t3f=re.sub(r'\bdouble\b','float',t3).replace('static float tri3(const V&Vc','static double tri3f(const std::vector<float>&Vc').replace('static thread_local V w3;w3.assign(n,0.)','static thread_local std::vector<float> w3;w3.assign(n,0.f)').replace('S.T[c][d]*(c==d?1:2)','(float)S.T[c][d]*(c==d?1:2)')
jf=t3f+'''static double jasf(const double*R,F&f){
  const int n=S.n,m=S.m;const float L=S.ac,iL=1/L,Lc=S.Lc,iLc=1/Lc,hf=.5f*L;const bool fcc=S.type==1,tri=S.tri;float*X=f.XF.data(),*Y=X+n+16,*Z=Y+n+16,*yx=f.YF.data(),*yy=yx+n+16,*yz=yy+n+16,*VV=f.VF.data();
  float cuf[2][KU],cef[2][KE];for(int s=0;s<2;s++){for(int k=0;k<KU;k++)cuf[s][k]=S.cu[s][k];for(int k=0;k<KE;k++)cef[s][k]=S.ce[s][k];}
  for(int i=0;i<n;i++){X[i]=R[3*i];Y[i]=R[3*i+1];Z[i]=R[3*i+2];}std::fill(f.YF.begin(),f.YF.end(),0.f);std::fill(f.VF.begin(),f.VF.end(),0.f);double us=0;
'''+pf.replace('for(int i=1;i<n;i++)for(int s=0;s<2;s++){','for(int i=1;i<n;i++)for(int s=0;s<2;s++){float u2=0;',1).rstrip()
assert jf.rstrip().endswith('}'); jf=jf.rstrip()[:-1]+'us+=u2;}\n'
jf+='''  for(int i=0;i<n;i++){f.Y[i]=R[3*i]+yx[i];f.Y[n+i]=R[3*i+1]+yy[i];f.Y[2*n+i]=R[3*i+2]+yz[i];}double lg=us;
  for(int k=0;k<S.nG;k++){const float kx=S.G[3*k],ky=S.G[3*k+1],kz=S.G[3*k+2];float a=0,b=0,c2=0,d=0;
    #pragma omp simd reduction(+:a,b)
    for(int i=0;i<m;i++){float p=kx*X[i]+ky*Y[i]+kz*Z[i];a+=std::cos(p);b+=std::sin(p);}
    #pragma omp simd reduction(+:c2,d)
    for(int i=m;i<n;i++){float p=kx*X[i]+ky*Y[i]+kz*Z[i];c2+=std::cos(p);d+=std::sin(p);}
    f.C[0][k]=a;f.C[1][k]=c2;f.Q[0][k]=b;f.Q[1][k]=d;}
  lg+=shells(f.C,f.Q);if(tri)lg+=tri3f(f.VF,n);return lg;}
'''
b=s.index('static double det64(F&f)'); s=s[:b]+jf+s[b:]
# all-electron moves

a=s.index('jm=jas(x.data(),*g);dm=det32(*g,nullptr);if(decide(jm,dm,em,hm)){memcpy(r,x.data(),8*N);jl=jm;dl=dm;el=em;he=hm;a++;std::swap(f,g);}}')
s=s.replace('jm=jas(x.data(),*g);dm=det32(*g,nullptr);if(decide(jm,dm,em,hm)){memcpy(r,x.data(),8*N);jl=jm;dl=dm;el=em;he=hm;a++;std::swap(f,g);}}','''jm=jas(x.data(),*g);dm=det32(*g,nullptr);
        double lu=std::log(ud(rng)),d=2*(jm+dm-jl-dl);bool ok=lu<d;hm=false;n0++;if(std::fabs(lu-d)<=MG){n1++;em=det64(*g);hm=true;if(!he){value(r,*h2);el=ldet(*h2);he=true;mxd=std::max(mxd,std::fabs(el-dl));}mxd=std::max(mxd,std::fabs(em-dm));ok=lu<2*(jm+em-jl-el);}
        if(ok){memcpy(r,x.data(),8*N);jl=jm;dl=dm;el=em;he=hm;a++;}}''')
#s=s.replace('jl=jas(r,*f),dl=det32(*f,nullptr),el=0;','jl=mode?jas(r,*f):jasf(r,*f),dl=det32(*f,nullptr),el=0;')
s=s.replace('F f0,f1;F*f=&f0,*g=&f1;V x(N);\n  #pragma omp for schedule(dynamic,1)\n  for(int k=0;k<nw;k++){std::mt19937_64 rng(seed*1000003+k);std::normal_distribution<double> nd;std::uniform_real_distribution<double> ud;double*r=R+(size_t)k*N,jl','F f0,f1,f2;F*f=&f0,*g=&f1,*h2=&f2;V x(N);\n  #pragma omp for schedule(dynamic,1)\n  for(int k=0;k<nw;k++){std::mt19937_64 rng(seed*1000003+k);std::normal_distribution<double> nd;std::uniform_real_distribution<double> ud;double*r=R+(size_t)k*N,jl'); assert 'h2=&f2' in s
open('sjb_lf2.cpp','w').write(s)
