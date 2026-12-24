// <S^2> per walker from positions x before the map: m - sum over all up-down swaps of psi(swapped)/psi. sg: sign from the determinants, amplitude is positive
extern "C" void spin2(int W,const double*Xin,double*out,double*bad){
  const int n=S.n,nu=S.nu,N=S.d2;
  #pragma omp parallel for schedule(dynamic,1)
  for(int iw=0;iw<W;iw++){ftz();Work w(S.np);Det D;const double*x0=Xin+(size_t)iw*N;V y(N);double lj;bool ok;double tot=0;bad[iw]=0;
    if(!forward(x0,y.data(),lj,w,false)){out[iw]=NAN;continue;}
    double c=core(x0,nullptr,w,D,0,nullptr,ok);int s0=D.sign;double l0=c-Usum(x0)+Usum(y.data());
    for(int a=0;a<nu;a++)for(int b=nu;b<n;b++){V q(y);std::swap(q[2*a],q[2*b]);std::swap(q[2*a+1],q[2*b+1]);V x(x0,x0+N);std::swap(x[2*a],x[2*b]);std::swap(x[2*a+1],x[2*b+1]);
      // labels only matter for the same or opposite spin speeds, which are equal here, so the map commutes with the swap: check it
      V z(N);double l1;forward(x.data(),z.data(),l1,w,false);double e=0;for(int i=0;i<N;i++)e=std::max(e,std::fabs(z[i]-q[i]));if(e>1e-9*S.L){bad[iw]+=1;continue;}
      double c1=core(x.data(),nullptr,w,D,0,nullptr,ok);tot+=s0*D.sign*std::exp(c1-Usum(x.data())+Usum(q.data())-l0);}
    out[iw]=nu-tot;}}
