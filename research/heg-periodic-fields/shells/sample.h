if constexpr(D==2){
 double p[26*H]={},t=trial[158+26],dy[H]={};
 const int S=h+1;
 const double a0=sqrt(2*pi/sqrt(3.));
 star::run<2>(n,1,L,a0,3.3,1.,x,p);
 star::run<2>(n,1,L,a0,2.75,2.75-a0,x,p+13*S);
 for(int i=0;i<26;i++){
  double m=trial[158+i];t+=m*p[S*i];
  for(int j=0;j<h;j++)dy[j]+=m*p[S*i+j+1];
 }
 double a1=1./hypot(1.,t),a2=t*a1;
 J+=asinh(t)+a2*a2*a2/6;
 for(int j=0;j<h;j++)v[1+j]+=dy[j]*a1*(1+.5*a2*a2*a1*a1);
}
