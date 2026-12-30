// log psi' at given physical positions y (inverts the map by fixed point, as the entry does); 1e300 marks a failed inversion
extern "C" void logpsiy(int W,const double*Y,double*out){
  #pragma omp parallel for schedule(dynamic,1)
  for(int iw=0;iw<W;iw++){ftz();const int N=S.d2;const double*y=Y+(size_t)iw*N;Work w(S.np);Det D;bool ok=true;V x(y,y+N),z(N);double err=0;
    for(int s=0;s<8&&ok;s++){V t(x);err=1e9;for(int it=0;it<160&&err>1e-12*S.L;it++){geom(x.data(),w);field<0>(w);V d(N,0.);scat(w.e0.data(),w.e1.data(),d.data());err=0;for(int i=0;i<N;i++){double q=t[i]-d[i]/8;err=std::max(err,std::fabs(q-x[i]));x[i]=q;}}if(!(err<1e-9*S.L))ok=false;}
    if(!ok){out[iw]=1e300;continue;}bool k2;double c=core(x.data(),nullptr,w,D,0,nullptr,k2);out[iw]=c-Usum(x.data())+Usum(y);}}

// inverse of the map: x for given y (nan marks a failed inversion)
extern "C" void invert(int W,const double*Y,double*X){
  #pragma omp parallel for schedule(dynamic,1)
  for(int iw=0;iw<W;iw++){ftz();const int N=S.d2;const double*y=Y+(size_t)iw*N;double*o=X+(size_t)iw*N;Work w(S.np);V x(y,y+N);double err=0;bool ok=true;
    for(int s=0;s<8&&ok;s++){V t(x);err=1e9;for(int it=0;it<160&&err>1e-14*S.L;it++){geom(x.data(),w);field<0>(w);V d(N,0.);scat(w.e0.data(),w.e1.data(),d.data());err=0;for(int i=0;i<N;i++){double q=t[i]-d[i]/8;err=std::max(err,std::fabs(q-x[i]));x[i]=q;}}if(!(err<1e-9*S.L))ok=false;}
    for(int i=0;i<N;i++)o[i]=ok?x[i]:NAN;}}
