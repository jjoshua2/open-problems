// Insert after the existing amplitude limiter. Coefficients 154:157 and offset 157.
if constexpr(D==2){
 struct Edge {int i,j,s;double dx,dy,w,dw;C z;};
 Edge edges[M*M/2];int ne=0; C A[3][M]={};
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
  double dx=x[2*i]-x[2*j],dy=x[2*i+1]-x[2*j+1];
  dx-=L*nearbyint(dx/L);dy-=L*nearbyint(dy/L);
  double rr=dx*dx+dy*dy;if(rr>=3.3*3.3||rr==0)continue;
  double R=sqrt(rr),t=min(3.3-R,1.),a=rr*sqrt(3.)/(2*pi);
  double w=a*a*a*exp(3-3*a),cut=t*t*t*(10-15*t+6*t*t);
  double dw=w*((6-6*a)/R*cut-30*t*t*sq(1-t));w*=cut;
  C z=C(dx*dx-dy*dy,2*dx*dy)/rr;
  int spin=((i<u)==(j<u))?1:-1;
  edges[ne++]={i,j,spin,dx/R,dy/R,w/R,dw,z};
  C vals[3]={w*z,w*spin*z,w*z*z*z};
  for(int m=0;m<3;m++){A[m][i]+=vals[m];A[m][j]+=vals[m];}
 }
 double y=trial[157];
 for(int m=0;m<3;m++)for(int i=0;i<n;i++)y+=trial[154+m]*norm(A[m][i])/n;
 double W=1+2*y+2*y*y;
 J+=.5*log(W);
 double gain=2*(1+2*y)/W/n;
 for(int l=0;l<ne;l++){
  auto &e=edges[l];int i=e.i,j=e.j;
  C z=e.z;
  C a=z*(trial[154]*conj(A[0][i]+A[0][j])+e.s*trial[155]*conj(A[1][i]+A[1][j]));
  C b=z*z*z*trial[156]*conj(A[2][i]+A[2][j]);
  double rd=gain*e.dw*real(a+b),ang=-gain*e.w*imag(2.*a+6.*b);
  double du=rd*e.dx-ang*e.dy,dv=rd*e.dy+ang*e.dx;
  v[1+2*i]+=du;v[1+2*j]-=du;v[2+2*i]+=dv;v[2+2*j]-=dv;
 }
}
