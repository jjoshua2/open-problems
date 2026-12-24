s=open('sjb_q14.cpp').read()
def R(a,b,c=None):
    global s
    k=s.count(a); assert k>=1 and (c is None or k==c),(k,a[:80]); s=s.replace(a,b)
R("struct Sys{int n,m,S,nG,nk; double L,Lc,","struct Sys{int n,m,ms[2],off[2],S,nG,nks[2],type; double A[9],Ai[9],ac,Lc,",1)
R("std::vector<double> G,k;","std::vector<double> G,k[2];",1)
i=s.index('extern "C" void setup'); j=s.index('extern "C" void setpar')
s=s[:i]+r'''
// cell rows A (bohr); type 0 simple cubic side ac, 1 fcc with cubic side ac
static inline void wrap3(double*r){double f[3];for(int a=0;a<3;a++){f[a]=r[0]*S.Ai[a]+r[1]*S.Ai[3+a]+r[2]*S.Ai[6+a];f[a]=std::floor(f[a]);}for(int a=0;a<3;a++)r[a]-=f[0]*S.A[a]+f[1]*S.A[3+a]+f[2]*S.A[6+a];}
extern "C" void setup(int nu,int nd,const double*A,const double*Ai,int type,double ac,double Lc,int ns,int nG,const double*G,const int*sh,int nku,const double*ku,int nkd,const double*kd,double kap){
  scipy_openblas_set_num_threads64_(1);int n=nu+nd;S.n=n;S.m=nu;S.ms[0]=nu;S.ms[1]=nd;S.off[0]=0;S.off[1]=nu;memcpy(S.A,A,72);memcpy(S.Ai,Ai,72);S.type=type;S.ac=ac;S.Lc=Lc;S.S=ns;S.nG=nG;S.nks[0]=nku;S.nks[1]=nkd;S.G.assign(G,G+3*nG);S.sh.assign(sh,sh+nG);S.k[0].assign(ku,ku+3*nku);S.k[1].assign(kd,kd+3*nkd);
  S.kap=kap;double om=std::fabs(A[0]*(A[4]*A[8]-A[5]*A[7])-A[1]*(A[3]*A[8]-A[5]*A[6])+A[2]*(A[3]*A[7]-A[4]*A[6]));double cut=4*kap*kap*29.,tot=0;S.ex.clear();S.ey.clear();S.ez0.clear();S.ez1.clear();S.ew.clear();int mm=0;
  double B[9];for(int a=0;a<3;a++)for(int c=0;c<3;c++)B[3*a+c]=2*M_PI*Ai[3*c+a]; // rows b_a = 2 pi (A^-1)^T
  for(int a=0;a<3;a++){double l=std::sqrt(A[3*a]*A[3*a]+A[3*a+1]*A[3*a+1]+A[3*a+2]*A[3*a+2]);mm=std::max(mm,(int)(std::sqrt(cut)*l/(2*M_PI))+1);}
  auto g2=[&](int a,int b,int z){double q=0;for(int c=0;c<3;c++){double v=a*B[c]+b*B[3+c]+z*B[6+c];q+=v*v;}return q;};
  int used=0;for(int a=0;a<=mm;a++)for(int b=-mm;b<=mm;b++){int z0=1e6,z1=-1e6;for(int z=-mm;z<=mm;z++){if(!(a>0||(a==0&&b>0)||(a==0&&b==0&&z>0)))continue;if(g2(a,b,z)>cut)continue;z0=std::min(z0,z);z1=std::max(z1,z);}
    if(z1<z0)continue;S.ex.push_back(a);S.ey.push_back(b);S.ez0.push_back(z0);S.ez1.push_back(z1);for(int z=z0;z<=z1;z++){double q=g2(a,b,z),w=2*(4*M_PI/om)*std::exp(-q/(4*kap*kap))/q;S.ew.push_back(w);tot+=w;used=std::max(used,std::max(std::abs(b),std::max(a,std::abs(z))));}}
  S.mm=used;double bg=M_PI/(kap*kap*om);
  double xi=tot-2*kap/std::sqrt(M_PI)-bg;for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++)for(int z=-3;z<=3;z++){double r=0;for(int c=0;c<3;c++){double v=a*A[c]+b*A[3+c]+z*A[6+c];r+=v*v;}r=std::sqrt(r);if(r>0)xi+=std::erfc(kap*r)/r;}
  S.vc=-.5*n*(n-1)*bg+.5*n*xi-.5*n*tot;}
'''+s[j:]
R("W(){n=S.n;int m=S.m;","W(){n=S.n;int m=std::max(S.ms[0],S.ms[1]);",1)
R("const int n=S.n,m=S.m;const double L=S.L,iL=1/L,Lc=S.Lc,iLc=1/Lc;","const int n=S.n,m=S.m;const double L=S.ac,iL=1/L,Lc=S.Lc,iLc=1/Lc,hf=.5*L;const bool fcc=S.type==1;",1)
old="for(int j=0;j<n;j++){double a=xi-X[j],b=yi-Y[j],c=zi-Z[j];a-=L*std::nearbyint(a*iL);b-=L*std::nearbyint(b*iL);c-=L*std::nearbyint(c*iL);dx[j]=a;dy[j]=b;dz[j]=c;xx[j]=std::sqrt(a*a+b*b+c*c)*iLc;}"
new=old[:-1].replace("dx[j]=a;","if_fcc;dx[j]=a;")+"}"
f="double u=std::fabs(a),v=std::fabs(b),w_=std::fabs(c),mn=std::min(u,std::min(v,w_));double on=(u+v+w_-mn>hf)?hf:0.;a-=std::copysign(u>mn?on:0.,a);b-=std::copysign(v>mn?on:0.,b);c-=std::copysign(w_>mn?on:0.,c);"
R(old,"if(fcc)"+old.replace("dx[j]=a;",f+"dx[j]=a;",1)+"\n    else for(int j=0;j<n;j++)"+old[len("for(int j=0;j<n;j++)"):],1)
R("    #pragma omp simd\n    if(fcc)","    if(fcc)\n    #pragma omp simd\n    ",1)
R("int j0=(i<m)==(s==0)?0:m;","int t_=(i<m)==(s==0)?0:1,j0=t_?m:0,mc=S.ms[t_];")
R("j<j0+m;","j<j0+mc;")
# determinants in core
R("I M=m,info,lw=64*m;\n  for(int s=0;s<2;s++){double*P=w.ph[s].data();const int nk=S.nk;","for(int s=0;s<2;s++){const int m=S.ms[s],of=S.off[s];if(!m)continue;I M=m,info,lw=64*m;double*P=w.ph[s].data();const int nk=S.nks[s];",1)
R("w.Y[0][s*m+i],yy=w.Y[1][s*m+i],yz=w.Y[2][s*m+i]","w.Y[0][of+i],yy=w.Y[1][of+i],yz=w.Y[2][of+i]",1)
R("const double*k=S.k.data();","const double*k=S.k[s].data();",1)
R("w.Gd[c][s*m+i]=q;","w.Gd[c][of+i]=q;",1)
# potential: fractional coordinates
R("double c=2*M_PI/S.L;int st=2*m2+1;","int st=2*m2+1;",1)
R("double cc=std::cos(c*R[3*i+a]),ss=std::sin(c*R[3*i+a]),","double fr=2*M_PI*(R[3*i]*S.Ai[a]+R[3*i+1]*S.Ai[3+a]+R[3*i+2]*S.Ai[6+a]),cc=std::cos(fr),ss=std::sin(fr),",1)
# full
R("const int n=S.n,m=S.m,N3=3*n,m3=3*m;","const int n=S.n,m=S.m,N3=3*n;",1)
R("w.K.resize((size_t)m3*m3);I M3=m3,NN=N3,M=m;double one=1,zero=0;\n  for(int s=0;s<2;s++){","double one=1,zero=0;\n  for(int s=0;s<2;s++){const int m=S.ms[s],m3=3*m;if(!m)continue;w.K.resize((size_t)m3*m3);I M3=m3,NN=N3,M=m;",1)
R("J+(size_t)N3*m3*s","J+(size_t)N3*3*S.off[s]",1)
R("const int nk=S.nk;auto Kx","const int nk=S.nks[s];const double*kv=S.k[s].data();auto Kx",1)
R("double x=S.k[3*a],y=S.k[3*a+1],z=S.k[3*a+2],kk","double x=kv[3*a],y=kv[3*a+1],z=kv[3*a+2],kk",1)
R("for(int i=0;i<N;i++)r[i]=x[i]-S.L*std::floor(x[i]/S.L);","memcpy(r,x.data(),8*N);for(int i=0;i<N;i+=3)wrap3(r+i);",1)
R("for(int i=0;i<N;i++)x[i]-=S.L*std::floor(x[i]/S.L);double m=core","for(int i=0;i<N;i+=3)wrap3(&x[i]);double m=core",1)
s=s.replace("// Fast CPU kernels: 3D electron gas, unpolarized, simple cubic cell, Gamma point.","// Fast CPU kernels: 3D electron gas, any spin polarization, simple cubic or fcc cell, Gamma point.")
assert 'S.L*' not in s and 'S.L;' not in s and 'S.nk;' not in s
open('sjb.cpp','w').write(s)
i=s.index("// The verifier's sampler"); s=s[:i]+"// The verifier's sampler: Gaussian Metropolis with all-electron (mode 0) or one-electron (mode 1) moves, positions wrapped into the cell\n"+open('fast.inc').read(); open('sjb.cpp','w').write(s)
# ---- per-electron cap of the three-body exponent: sum_i cap tanh(w_i/cap), w_i = sum_cd T_cd V_ic.V_id
s=open('sjb.cpp').read()
R("double L,Lc,cu","double L,Lc,cu") if False else None
R("bool tri; std::vector<double> G","double cap=2; bool tri; std::vector<double> G",1)
R('extern "C" void setpar','extern "C" void setcap(double c){S.cap=c;}\nextern "C" void setpar',1)
R("struct W{ int n; V dx,","struct W{ int n; V w3,f1,f2,U,dx,",1)
R("Vc.resize(NC*3*n);Wc.resize(NC*3*n);","Vc.resize(NC*3*n);Wc.resize(NC*3*n);U.resize(NC*3*n);w3.resize(n);f1.resize(n);f2.resize(n);",1)
i=s.index("  if(tri){double f=0;for(int c=0;c<NC;c++){double*o=&w.Wc"); j=s.index("  if(!gr)return lg;")
s=s[:i]+'''  if(tri){double f=0;std::fill(w.w3.begin(),w.w3.end(),0.);for(int c=0;c<NC;c++){double*o=&w.U[c*3*n];memset(o,0,24*n);for(int d=0;d<NC;d++){double t=S.T[c][d];if(t==0)continue;const double*v=&w.Vc[d*3*n];for(int i=0;i<3*n;i++)o[i]+=2*t*v[i];}const double*v=&w.Vc[c*3*n];for(int a=0;a<3;a++)for(int i=0;i<n;i++)w.w3[i]+=.5*o[a*n+i]*v[a*n+i];}
    for(int i=0;i<n;i++){double t=std::tanh(w.w3[i]/S.cap);f+=S.cap*t;w.f1[i]=1-t*t;w.f2[i]=-2*t*(1-t*t)/S.cap;}
    for(int c=0;c<3*NC;c++){const double*u=&w.U[c*n];double*o=&w.Wc[c*n];for(int i=0;i<n;i++)o[i]=u[i]*w.f1[i];}lg+=f;}
'''+s[j:]
R("double MM[2][NB][NB];memset(MM,0,sizeof MM);","double MM[2][NB][NB];memset(MM,0,sizeof MM);double gs[3]={0,0,0},g2s=0;",1)
R("double*lv=LV[k+NB*s];lv[0]+=y*a;lv[1]+=y*b;lv[2]+=y*c;}","double*lv=LV[k+NB*s];lv[0]+=y*a;lv[1]+=y*b;lv[2]+=y*c;}\n          {double h[3]={0,0,0},z_=0;for(int k=0;k<NB;k++){const double*u_=&w.U[(k+NB*s)*3*n];double ux=u_[i],uy=u_[n+i],uz=u_[2*n+i];h[0]+=gv[k]*ux;h[1]+=gv[k]*uy;h[2]+=gv[k]*uz;z_+=g1[k]*ix*iL2*(ux*a+uy*b+uz*c);}h[0]+=z_*a;h[1]+=z_*b;h[2]+=z_*c;for(int l=0;l<3;l++){gs[l]+=h[l];g2s+=h[l]*h[l];}}",1)
R("lap+=t*q;}\n  }","lap+=t*q*w.f1[i];}\n    if(tri)lap+=w.f2[i]*(g2s+gs[0]*gs[0]+gs[1]*gs[1]+gs[2]*gs[2]);\n  }",1)
R("for(int i=0;i<3*n;i++)q+=a[i]*b[i];Ft[t]=q*(c==d?1:2);","for(int l=0;l<3;l++)for(int i=0;i<n;i++)q+=a[l*n+i]*b[l*n+i]*(tri?w.f1[i]:1.);Ft[t]=q*(c==d?1:2);",1)
i=s.index("static double tri3("); j=s.index("static double shells(")
s=s[:i]+'''static double tri3(const V&Vc,int n){static thread_local V w3;w3.assign(n,0.);double*w=w3.data();const double*v=Vc.data();for(int c=0;c<NC;c++)for(int d=0;d<=c;d++){double t=S.T[c][d]*(c==d?1:2);if(t==0)continue;const double*a=v+c*3*n,*b=v+d*3*n;
  #pragma omp simd
  for(int i=0;i<n;i++)w[i]+=t*(a[i]*b[i]+a[n+i]*b[n+i]+a[2*n+i]*b[2*n+i]);}
  double f=0;const double q=S.cap,iq=1/q;
  #pragma omp simd reduction(+:f)
  for(int i=0;i<n;i++)f+=std::tanh(w[i]*iq);
  return q*f;}
'''+s[j:]
s=s.replace("sum_i sum_cd T_cd V_ic.V_id +","sum_i cap tanh(sum_cd T_cd V_ic.V_id / cap) +")
open('sjb.cpp','w').write(s)
