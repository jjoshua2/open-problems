// Exact y-space gradients and Laplacians of every factor, so the local energy of any reweighted combination is a quadratic form.
// Features: 0 det+backflow+cusp part of u | 1-8 u same | 9-16 u opposite | 17-24 charge shells | 25-32 spin shells | 33 P=-t Vsoft | 34 -|LD|^2/(2t) | 35 F(p=1) | 36 U(y)-U(x) | 37.. W(p_j) | then 78 three-electron terms
static const int NF0=37, NB=44;
static void rel(const double*G,V*g){int N=S.d2;for(int p=0;p<S.np;p++){int i=2*S.pi[p],k=2*S.pk[p];
  g[0][p]=G[i+N*i]+G[k+N*k]-2*G[i+N*k];g[2][p]=G[i+1+N*(i+1)]+G[k+1+N*(k+1)]-2*G[i+1+N*(k+1)];g[1][p]=G[i+N*(i+1)]+G[k+N*(k+1)]-G[i+N*(k+1)]-G[k+N*(i+1)];}}
static void Usin(const double*x,const V*g,double&val,double&lap,double*grad){double L=S.L,rs2=S.rs*S.rs;val=lap=0;memset(grad,0,8*S.d2);
  for(int p=0;p<S.np;p++){int i=2*S.pi[p],k=2*S.pk[p];double u=PI/L*(x[i]-x[k]),v=PI/L*(x[i+1]-x[k+1]),su=std::sin(u),sv=std::sin(v),q=L*L/(PI*PI)*(su*su+sv*sv),qx=L/PI*std::sin(2*u),qy=L/PI*std::sin(2*v),qxx=2*std::cos(2*u),qyy=2*std::cos(2*v);
    double ga=S.same[p]?1./3:1.,sq=std::sqrt(q),e=ga*std::exp(-16*q/rs2),f=sq*e,c=16/rs2,f1=e*(.5/sq-c*sq),f2=e*(-.25/(q*sq)-c/sq+c*c*sq);
    val+=f;double a=f1*qx,b=f1*qy;grad[i]+=a;grad[i+1]+=b;grad[k]-=a;grad[k+1]-=b;
    lap+=g[0][p]*(f2*qx*qx+f1*qxx)+2*g[1][p]*f2*qx*qy+g[2][p]*(f2*qy*qy+f1*qyy);}}
extern "C" int nfeat(int nw){return NF0+nw;}
// out per walker: V (hartree), h[nf], lap[nf], gram[nf*nf], oeta[16]; y
extern "C" void measure(int W,const double*X,int nw,const double*pw,double*Vo,double*Ho,double*La,double*Gr,double*Oe,double*Y,const int*mask,const double*cf,double*Va){
  const int nf=NF0+nw+NT,n=S.n,N=S.d2,np=S.np,nu=S.nu;const double L=S.L,t=S.t;
  #pragma omp parallel for schedule(dynamic,1)
  for(int iw=0;iw<W;iw++){ftz();const double*x=X+(size_t)iw*N;double*y=Y+(size_t)iw*N,*H=Ho+(size_t)iw*nf,*la=La+(size_t)iw*nf;Work w(np);Det D;I NN=N,info;
    memset(H,0,8*nf);memset(la,0,8*nf);
    // forward, store factors
    std::vector<V> pos(9,V(N)),Bk(8,V(N*N));memcpy(pos[0].data(),x,8*N);bool ok=true;
    for(int s=0;s<8&&ok;s++){geom(pos[s].data(),w);field<1>(w);pairmat(w.h,Bk[s].data(),.125,1.);BL(dpotrf)("L",&NN,Bk[s].data(),&NN,&info);if(info)ok=false;V d(N,0.);scat(w.e0.data(),w.e1.data(),d.data());for(int i=0;i<N;i++)pos[s+1][i]=pos[s][i]+d[i]/8;}
    memcpy(y,pos[8].data(),8*N);if(!ok){Vo[iw]=BAD;continue;}
    // backward: Z=dx/dy, G=Z Z^T, l=Lap_y x
    V Z(N*N,0.),G(N*N,0.),l(N,0.),l2(N),g[3],gI[3];for(auto&v:g)v.resize(np);for(auto&v:gI)v.resize(np);for(int i=0;i<N;i++)Z[i+N*i]=1;
    for(int s=7;s>=0;s--){I one=1;BL(dpotrs)("L",&NN,&NN,Bk[s].data(),&NN,Z.data(),&NN,&info);mm('N','T',N,N,N,Z.data(),N,Z.data(),N,G.data(),N);rel(G.data(),g);geom(pos[s].data(),w);field<2>(w);
      for(int p=0;p<np;p++){w.e0[p]=-.125*(w.g3[0][p]*g[0][p]+2*w.g3[1][p]*g[1][p]+w.g3[2][p]*g[2][p]);w.e1[p]=-.125*(w.g3[1][p]*g[0][p]+2*w.g3[2][p]*g[1][p]+w.g3[3][p]*g[2][p]);}
      scat(w.e0.data(),w.e1.data(),l.data());BL(dpotrs)("L",&NN,&one,Bk[s].data(),&NN,l.data(),&NN,&info);}
    // now at x: geometry, field, g valid
    V gx((size_t)N*nf,0.); auto col=[&](int f){return gx.data()+(size_t)N*f;};
    V al(np),be(np);for(int p=0;p<np;p++){double u=w.dx[p]/w.r[p],v=w.dy[p]/w.r[p];al[p]=u*u*g[0][p]+2*u*v*g[1][p]+v*v*g[2][p];be[p]=g[0][p]+g[2][p]-al[p];}
    auto rad=[&](int f,auto fun){V a(np),b(np);double h=0,q=0;for(int p=0;p<np;p++){double v,v1,v2;fun(p,w.r[p],v,v1,v2);h+=v;double c=v1/w.r[p];q+=v2*al[p]+c*be[p];a[p]=c*w.dx[p];b[p]=c*w.dy[p];}H[f]+=h;la[f]+=q;scat(a.data(),b.data(),col(f));};
    const double Lc=S.Lc;
    rad(0,[&](int p,double r,double&v,double&v1,double&v2){double C[2]={0,-(S.same[p]?1./3:1.)/(Lc*Lc*Lc)};poly(r,C,2,Lc,v,v1,v2);});
    for(int sp=0;sp<2;sp++)for(int m=0;m<8;m++)rad(1+8*sp+m,[&](int p,double r,double&v,double&v1,double&v2){if((S.same[p]?0:1)!=sp){v=v1=v2=0;return;}double C[9]={0};if(m==0){C[0]=1;C[1]=3;}else C[m+1]=1;poly(r/Lc,C,9,1.,v,v1,v2);v1/=Lc;v2/=Lc*Lc;});
    const double wt=4*std::sqrt(t),wk=1/S.kap;
    rad(33,[&](int,double r,double&v,double&v1,double&v2){double a,a1,a2,b,b1,b2;erfr(r,wt,a,a1,a2);erfr(r,wk,b,b1,b2);v=-t*(a-b);v1=-t*(a1-b1);v2=-t*(a2-b2);});
    for(int j=0;j<nw;j++){double s=pw[j]*t,ws=4*std::sqrt(s);rad(NF0+j,[&](int,double r,double&v,double&v1,double&v2){double a,a1,a2,b,b1,b2;erfr(r,ws,a,a1,a2);erfr(r,wt,b,b1,b2);v=-s*(a-b);v1=-s*(a1-b1);v2=-s*(a2-b2);});}
    // Fourier
    {V co,si;phases(x,co,si,S.nm);int nm=S.nm;double kk=2*PI/L;V A((size_t)N*2*nm),Ay((size_t)N*2*nm);
      for(int k=0;k<nm;k++){double kx=kk*S.ma[k],ky=kk*S.mb[k];double*a=&A[(size_t)N*2*k],*b=a+N;const double*c=&co[(size_t)k*n],*s=&si[(size_t)k*n];for(int i=0;i<n;i++){a[2*i]=-kx*s[i];a[2*i+1]=-ky*s[i];b[2*i]=kx*c[i];b[2*i+1]=ky*c[i];}}
      mm('T','N',N,2*nm,N,Z.data(),N,A.data(),N,Ay.data(),N);
      V As;As.assign((size_t)N*2*S.nlow,0.);V Asy(As.size());for(int k=0;k<2*S.nlow;k++)for(int i=0;i<N;i++)As[(size_t)N*k+i]=(i<2*nu?1:-1)*A[(size_t)N*k+i];if(S.nlow)mm('T','N',N,2*S.nlow,N,Z.data(),N,As.data(),N,Asy.data(),N);
      for(int k=0;k<nm;k++){double kx=kk*S.ma[k],ky=kk*S.mb[k];const double*c=&co[(size_t)k*n],*s=&si[(size_t)k*n];
        auto one=[&](bool spin,const double*ay,double&h,double&lp,double&C,double&Q){C=Q=0;double tc=0,ts=0,nn=0;for(int i=0;i<n;i++){double z=spin&&i>=nu?-1:1,kg=kx*kx*G[2*i+N*(2*i)]+2*kx*ky*G[2*i+N*(2*i+1)]+ky*ky*G[2*i+1+N*(2*i+1)];C+=z*c[i];Q+=z*s[i];tc-=z*c[i]*kg;ts-=z*s[i]*kg;}
          for(int i=0;i<2*N;i++)nn+=ay[i]*ay[i];h=C*C+Q*Q-n;lp=2*(nn+C*tc+Q*ts);};
        double h,lp,C,Q;one(false,&Ay[(size_t)N*2*k],h,lp,C,Q);const double*a=&A[(size_t)N*2*k],*b=a+N;
        auto add=[&](int f,double cc,double z2,double h,double lp,double C,double Q){H[f]+=cc*h;la[f]+=cc*lp;double*o=col(f);for(int i=0;i<N;i++){double z=i<2*nu?1:z2;o[i]+=cc*2*z*(C*a[i]+Q*b[i]);}};
        if(S.cP[k]!=0)add(33,S.cP[k],1,h,lp,C,Q);if(S.cF1[k]!=0)add(35,S.cF1[k],1,h,lp,C,Q);
        if(S.shell[k]>=0){add(17+S.shell[k],1.,1,h,lp,C,Q);one(true,&Asy[(size_t)N*2*k],h,lp,C,Q);add(25+S.shell[k],1.,-1,h,lp,C,Q);}}}
    // displacement cost
    {V d(N,0.),E(N*N),EG(N*N),T(N,0.);scat(w.e0.data(),w.e1.data(),T.data());} // e0,e1 hold the third-derivative contraction of step 0: not used
    {V T(N,0.),d(N,0.),E(N*N),EG(N*N),a(np),b(np);for(int p=0;p<np;p++){a[p]=w.g3[0][p]*g[0][p]+2*w.g3[1][p]*g[1][p]+w.g3[2][p]*g[2][p];b[p]=w.g3[1][p]*g[0][p]+2*w.g3[2][p]*g[1][p]+w.g3[3][p]*g[2][p];}scat(a.data(),b.data(),T.data());
      pairmat(w.h,E.data(),1.,0.);Work w2(np);w2.dx=w.dx;w2.dy=w.dy;w2.r=w.r;field<0>(w2);scat(w2.e0.data(),w2.e1.data(),d.data());mm('N','N',N,N,N,E.data(),N,G.data(),N,EG.data(),N);
      double q=0,tr=0,dt=0;for(int i=0;i<N;i++){q+=d[i]*d[i];dt+=d[i]*T[i];}for(int i=0;i<N*N;i++)tr+=EG[i]*E[i];double c=-1/(2*t);H[34]=c*q;la[34]=2*c*(dt+tr);double*o=col(34);for(int j=0;j<N;j++)for(int i=0;i<N;i++)o[i]+=2*c*E[i+N*j]*d[j];}
    V Uk(NC*N),Lk(NC*N),Jk(NC*n*4);std::vector<V> Ek;
    // three-electron block
    {const int f0=NF0+nw;Raw R(np,9);rawfield(w,R);V Vc,U;chanV(R,Vc);capU(Vc,U);V TT(NC*N,0.);std::vector<V> E(NC,V(N*N,0.)),EZ(NC,V(N*N));
      for(int b=0;b<6;b++){const double*A[9];for(int k=0;k<9;k++)A[k]=R.at(b,k);for(int p=0;p<np;p++){int c=2*b+(S.same[p]?0:1),i=2*S.pi[p],k=2*S.pk[p];double*t=&TT[c*N];double a=A[5][p]*g[0][p]+2*A[6][p]*g[1][p]+A[7][p]*g[2][p],d=A[6][p]*g[0][p]+2*A[7][p]*g[1][p]+A[8][p]*g[2][p];t[i]+=a;t[i+1]+=d;t[k]-=a;t[k+1]-=d;
          double*M=E[c].data(),x_=A[2][p],m_=A[3][p],y_=A[4][p];M[i+N*i]+=x_;M[i+1+N*i]+=m_;M[i+N*(i+1)]+=m_;M[i+1+N*(i+1)]+=y_;M[k+N*k]+=x_;M[k+1+N*k]+=m_;M[k+N*(k+1)]+=m_;M[k+1+N*(k+1)]+=y_;M[i+N*k]=M[k+N*i]=-x_;M[i+1+N*k]=M[k+N*(i+1)]=-m_;M[i+N*(k+1)]=M[k+1+N*i]=-m_;M[i+1+N*(k+1)]=M[k+1+N*(i+1)]=-y_;}}
      for(int c=0;c<NC;c++)mm('T','N',N,N,N,Z.data(),N,E[c].data(),N,EZ[c].data(),N); // column a = grad_y of V^c_a
      V gall((size_t)(NT+1)*NC*N,0.);double*gcor=&gall[(size_t)NT*NC*N]; // d feature_t / d V^c_a, and of the correction in feature 0
      for(int i=0;i<n;i++){double Gm[2*NC][2*NC];for(int a=0;a<2*NC;a++)for(int b=a;b<2*NC;b++){const double*u=&EZ[a/2][(size_t)N*(2*i+a%2)],*v=&EZ[b/2][(size_t)N*(2*i+b%2)];double q=0;
            #pragma omp simd reduction(+:q)
            for(int k=0;k<N;k++)q+=u[k]*v[k];
            Gm[a][b]=Gm[b][a]=q;}
        double Uu[NC][2],J[NC][2][2],Lu[NC][2]; // U, Jacobian, Laplacian of U in y (without the l part)
        for(int c=0;c<NC;c++){double x_=Vc[c*N+2*i],y_=Vc[c*N+2*i+1],v[2]={x_,y_},ia=1/S.cap,s=1/std::sqrt(1+(x_*x_+y_*y_)*ia),s3=s*s*s*ia,s5=3*s*s*s*s*s*ia*ia;Uu[c][0]=s*x_;Uu[c][1]=s*y_;
          for(int a=0;a<2;a++)for(int b=0;b<2;b++)J[c][a][b]=(a==b?s:0)-s3*v[a]*v[b];
          for(int a=0;a<2;a++){double q=0;for(int b=0;b<2;b++){q+=J[c][a][b]*TT[c*N+2*i+b];for(int d=0;d<2;d++){double h2=-s3*((a==b?v[d]:0)+(a==d?v[b]:0)+(b==d?v[a]:0))+s5*v[a]*v[b]*v[d];q+=h2*Gm[2*c+b][2*c+d];}}Lu[c][a]=q;}for(int a=0;a<2;a++){Uk[c*N+2*i+a]=Uu[c][a];Lk[c*N+2*i+a]=Lu[c][a];for(int b=0;b<2;b++)Jk[4*(c*n+i)+2*a+b]=J[c][a][b];}}
        double hh[NT],qq[NT],gv[NT][2*NC];memset(gv,0,sizeof gv);double w=0,lw=0,gw[2*NC]={0},Gw[2*NC];
        {int t=0;for(int c=0;c<NC;c++)for(int d=c;d<NC;d++,t++){double h=0,q=0;for(int a=0;a<2;a++){h+=Uu[c][a]*Uu[d][a];q+=Uu[c][a]*Lu[d][a]+Uu[d][a]*Lu[c][a];for(int b=0;b<2;b++)for(int e=0;e<2;e++)q+=2*J[c][a][b]*J[d][a][e]*Gm[2*c+b][2*d+e];}hh[t]=h;qq[t]=q;
          for(int b=0;b<2;b++)for(int a=0;a<2;a++){gv[t][2*c+b]+=J[c][a][b]*Uu[d][a];gv[t][2*d+b]+=J[d][a][b]*Uu[c][a];}
          double T=S.T3[c][d];if(T!=0){w+=T*h;lw+=T*q;for(int b=0;b<2*NC;b++)gw[b]+=T*gv[t][b];}}}
        double s0=1,s1=0,s2=0,ph=w;if(S.ct>0){double z=std::tanh(w/S.ct);ph=S.ct*z;s0=1-z*z;s1=-2*z*s0/S.ct;s2=(-2*s0*s0+4*z*z*s0)/(S.ct*S.ct);} // slope of the limited exponent and its derivatives
        double ww=0;for(int a=0;a<2*NC;a++){double q=0;for(int b=0;b<2*NC;b++)q+=Gm[a][b]*gw[b];Gw[a]=q;ww+=q*gw[a];}
        double ch=ph,cl=s0*lw+s1*ww;double cg[2*NC];for(int b=0;b<2*NC;b++)cg[b]=s0*gw[b]; // the limited exponent minus its linearisation in the strengths goes into feature 0
        {int t=0;for(int c=0;c<NC;c++)for(int d=c;d<NC;d++,t++){double wh=0;for(int b=0;b<2*NC;b++)wh+=Gw[b]*gv[t][b];double h=s0*hh[t],q=s0*qq[t]+hh[t]*(s1*lw+s2*ww)+2*s1*wh;H[f0+t]+=h;la[f0+t]+=q;double T=S.T3[c][d];ch-=T*h;cl-=T*q;
          for(int b=0;b<2*NC;b++){double z=s0*gv[t][b]+hh[t]*s1*gw[b];if(z==0)continue;cg[b]-=T*z;gall[(size_t)t*NC*N+(b/2)*N+2*i+b%2]+=z;}}}
        H[0]+=ch;la[0]+=cl;for(int b=0;b<2*NC;b++)gcor[(b/2)*N+2*i+b%2]+=cg[b];}
      V Ea((size_t)N*N*NC),oo((size_t)N*(NT+1));for(int c=0;c<NC;c++)memcpy(&Ea[(size_t)c*N*N],E[c].data(),8*(size_t)N*N);mm('N','N',N,NT+1,NC*N,Ea.data(),N,gall.data(),NC*N,oo.data(),N);
      for(int t=0;t<=NT;t++){double*o=t<NT?col(f0+t):col(0);for(int i=0;i<N;i++)o[i]+=oo[(size_t)t*N+i];}
      Ek=std::move(E);}
    // U(x) with metric G
    double u1,lu;V gu(N);Usin(x,g,u1,lu,gu.data());H[36]=-u1;la[36]=-lu;for(int i=0;i<N;i++)col(36)[i]=-gu[i];
    // determinant with backflow: q = x + sum over parameters of coefficient times displacement; M = dq/dx (row q, column x), T = second derivatives of q contracted with the metric
    // parameters: 0-15 polynomial eta (same, opposite) in the scaled form ((r/Lc-1)^3 (r/Lc)^l), 16-31 plane-wave shells, 32-43 bounded neighbour vectors
    {const double kk=2*PI/L; V gU(N);{for(int p=0;p<np;p++){gI[0][p]=gI[2][p]=2;gI[1][p]=0;}double a,b;Usin(y,gI,a,b,gU.data());for(double&v:gU)v*=mask?cf[36]:0;}
    auto addpar=[&](int b,double cf_,V&q,V&M,V&T){
      if(b<32){V a(np,0.),d(np,0.),ta(np,0.),tb(np,0.),hs[3];for(auto&v:hs)v.assign(np,0.);
        if(b<16){int sp=b/8;double C[8]={0};C[b%8]=1;for(int p=0;p<np;p++)if((S.same[p]?0:1)==sp){double e,e1,e2;poly(w.r[p]/Lc,C,8,1.,e,e1,e2);e*=cf_;e1*=cf_/Lc;e2*=cf_/(Lc*Lc);double r=w.r[p],X_=w.dx[p],Y_=w.dy[p],ux=X_/r,uy=Y_/r;a[p]=e*X_;d[p]=e*Y_;hs[0][p]=e+e1*ux*X_;hs[1][p]=e1*ux*Y_;hs[2][p]=e+e1*uy*Y_;
          double le=e2*al[p]+e1/r*be[p];ta[p]=le*X_+2*e1/r*(g[0][p]*X_+g[1][p]*Y_);tb[p]=le*Y_+2*e1/r*(g[1][p]*X_+g[2][p]*Y_);}}
        else{int sp=(b-16)/8,sh=(b-16)%8;for(int k=0;k<S.nlow;k++)if(S.shell[k]==sh){double mx=S.ma[k],my=S.mb[k],f=2*S.rs*cf_/std::sqrt(mx*mx+my*my);for(int p=0;p<np;p++)if((S.same[p]?0:1)==sp){double an=kk*(mx*w.dx[p]+my*w.dy[p]),sn=f*std::sin(an),cs=f*kk*std::cos(an);a[p]+=mx*sn;d[p]+=my*sn;hs[0][p]+=mx*mx*cs;hs[1][p]+=mx*my*cs;hs[2][p]+=my*my*cs;double z=-sn*kk*kk*(mx*mx*g[0][p]+2*mx*my*g[1][p]+my*my*g[2][p]);ta[p]+=mx*z;tb[p]+=my*z;}}}
        scat(a.data(),d.data(),q.data());scat(ta.data(),tb.data(),T.data());
        for(int p=0;p<np;p++){double u=hs[0][p],v=hs[1][p],z=hs[2][p];if(u==0&&v==0&&z==0)continue;int i=2*S.pi[p],k=2*S.pk[p];for(int t=0;t<2;t++){int e=t?k:i,f=t?i:k;M[e+N*e]+=u;M[e+1+N*e]+=v;M[e+N*(e+1)]+=v;M[e+1+N*(e+1)]+=z;M[e+N*f]-=u;M[e+1+N*f]-=v;M[e+N*(f+1)]-=v;M[e+1+N*(f+1)]-=z;}}}
      else{int c=b-32;double f=S.rs*cf_;for(int i=0;i<N;i++){q[i]+=f*Uk[c*N+i];T[i]+=f*Lk[c*N+i];}const double*E=Ek[c].data();for(int j=0;j<N;j++)for(int i=0;i<n;i++){const double*J=&Jk[4*(c*n+i)];double u=E[2*i+N*j],v=E[2*i+1+N*j];M[2*i+N*j]+=f*(J[0]*u+J[1]*v);M[2*i+1+N*j]+=f*(J[2]*u+J[3]*v);}}};
    auto detpart=[&](const V&q,const V&M,const V&T,double&h0,double&la0,double*o){V AG(N*N),KK(N*N),lq(T);for(int j=0;j<N;j++)for(int i=0;i<N;i++)lq[i]+=M[i+(size_t)N*j]*l[j];
      mm('N','N',N,N,N,M.data(),N,G.data(),N,AG.data(),N);mm('N','T',N,N,N,AG.data(),N,M.data(),N,KK.data(),N);
      dets(q.data(),D,true);h0+=D.lg;double lp=0;for(int i=0;i<N;i++)lp+=D.gq[i]*(lq[i]);
      int m=nu;V Bm[2];for(auto&v:Bm)v.resize(m*m);
      for(int s=0;s<S.ns;s++){double*inv=&D.Inv[s*m*m];for(int c=0;c<2;c++)mm('N','N',m,m,m,inv,m,D.Dx[c].data()+s*m*m,m,Bm[c].data(),m); // Bm[c][l + m*i] = sum_j inv[l,j] dphi_j(q_i)/dc
        for(int i=0;i<m;i++){int e=2*(s*m+i);const double*z=&q[e];double k00=KK[e+N*e],k01=KK[e+N*(e+1)],k11=KK[e+1+N*(e+1)];int nk=S.korb.size();for(int j=0;j<nk;j++){double kx=S.korb[j][0],ky=S.korb[j][1],an=kx*z[0]+ky*z[1],kg=kx*kx*k00+2*kx*ky*k01+ky*ky*k11;lp-=kg*(std::cos(an)*inv[i+m*(1+j)]+std::sin(an)*inv[i+m*(1+nk+j)]);}
          for(int l_=0;l_<m;l_++){int f=2*(s*m+l_);for(int c=0;c<2;c++)for(int c2=0;c2<2;c2++)lp-=Bm[c][l_+m*i]*Bm[c2][i+m*l_]*KK[(e+c)+N*(f+c2)];}}}
      double gl=0;V go(N,0.);for(int j=0;j<N;j++){double z=0;for(int i=0;i<N;i++)z+=M[i+(size_t)N*j]*D.gq[i];go[j]=z;}for(int i=0;i<N;i++)gl+=go[i]*l[i];la0+=lp-gl;for(int i=0;i<N;i++)o[i]+=go[i];};
    V o0(col(0),col(0)+N),q0(x,x+N),M0(N*N,0.),T0(N,0.);for(int i=0;i<N;i++)M0[i+N*i]=1;
    for(int b=0;b<NB;b++){double cf_=b<16?S.ce[b/8][b%8]*Lc*Lc*Lc*std::pow(Lc,b%8):b<32?S.bpw[(b-16)/8][(b-16)%8]:S.bu[b-32];if(cf_!=0)addpar(b,cf_,q0,M0,T0);}
    double h00=H[0],l00=la[0];detpart(q0,M0,T0,H[0],la[0],col(0));V gq0(D.gq);
    // derivatives by every active backflow parameter: log psi exactly, the kinetic terms by a forward difference
    if(mask){double*oe=Oe+(size_t)NB*iw,*de=Va+(size_t)NB*iw;V gr(N,0.);for(int f=1;f<nf;f++)if(cf[f]!=0)for(int i=0;i<N;i++)gr[i]+=cf[f]*col(f)[i];
      auto form=[&](V o,double la_){double q=la_;for(int i=0;i<N;i++){q+=o[i]*l[i];o[i]+=gr[i];}V oy(N);mm('T','N',N,1,N,Z.data(),N,o.data(),N,oy.data(),N);for(int i=0;i<N;i++)q+=oy[i]*(oy[i]+2*gU[i]);return q;}; // laplacian + |grad|^2 up to a constant
      double f0=form(V(col(0),col(0)+N),la[0]);const double de_=1e-5;
      for(int b=0;b<NB;b++){oe[b]=de[b]=0;if(!mask[b])continue;V q(q0),M(M0),T(T0);addpar(b,de_,q,M,T);for(int i=0;i<N;i++)oe[b]+=gq0[i]*(q[i]-q0[i])/de_;V o(o0);double h=h00,la0=l00;detpart(q,M,T,h,la0,o.data());de[b]=-.5*(form(o,la0)-f0)/de_;}}
    }
    for(int f=0;f<nf;f++){double q=0,*o=col(f);for(int i=0;i<N;i++)q+=o[i]*l[i];la[f]+=q;}
    V gy((size_t)N*nf);mm('T','N',N,nf,N,Z.data(),N,gx.data(),N,gy.data(),N);
    // U(y) and the potential, flat metric
    geom(y,w);for(int p=0;p<np;p++){gI[0][p]=gI[2][p]=2;gI[1][p]=0;}Usin(y,gI,u1,lu,gu.data());H[36]+=u1;la[36]+=lu;for(int i=0;i<N;i++)gy[(size_t)N*36+i]+=gu[i];
    double v=S.vconst;for(int p=0;p<np;p++)v+=std::erfc(S.kap*w.r[p])/w.r[p];{V co,si;phases(y,co,si,S.nm);for(int k=0;k<S.nm;k++)if(S.cV[k]>0){double C=0,Q=0;for(int i=0;i<n;i++){C+=co[(size_t)k*n+i];Q+=si[(size_t)k*n+i];}v+=S.cV[k]*(C*C+Q*Q-n);}}Vo[iw]=v;
    mm('T','N',nf,nf,N,gy.data(),N,gy.data(),N,Gr+(size_t)iw*nf*nf,nf);
  }}
