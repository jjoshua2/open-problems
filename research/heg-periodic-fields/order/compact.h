// Additional log amplitude using two contractions. No modification of nodes.
if constexpr(D==2){
  double y=trial[160],dy[H]={};
  struct Bond {int j;double dx,dy,w,dw,iv;C z;};
  Bond edges[M];
  for(int i=0;i<n;i++){
   double m0=0,w2=0,w3=0;C a=0,b=0;int ne=0;
   for(int j=0;j<n;j++)if(i!=j){
    double dx=x[2*j]-x[2*i],dy0=x[2*j+1]-x[2*i+1];
    dx-=L*nearbyint(dx/L);dy0-=L*nearbyint(dy0/L);
    double rr=sq(dx)+sq(dy0);if(rr==0||rr>=3.3*3.3)continue;
    double r=sqrt(rr),t=min(3.3-r,1.),u=rr*sqrt(3.)/(2*pi);
    double f=u*u*u*exp(3-3*u),p=t*t*t*(10-15*t+6*t*t),w=f*p;
    double dw=f*((6-6*u)*p/r-30*t*t*sq(1-t));
    C z=C(dx,dy0)/r;
    edges[ne++]={j,dx/r,dy0/r,w,dw,1/r,z};
    m0+=w;w2+=w*w;w3+=w*w*w;a+=w*z;b+=w*w*z;
   }
   double s=norm(a)-w2,c0=trial[158],c1=trial[159];
   y+=c0*(m0*m0*m0-3*m0*w2+2*w3)+c1*(m0*s-2*real(a*conj(b))+2*w3);
   for(int j=0;j<ne;j++){
    auto &e=edges[j];double w=e.w;
    C ac=e.z*conj(a),bc=e.z*conj(b);
    double r=e.dw*(c0*(3*(m0*m0-w2)-6*m0*w+6*w*w)
                 +c1*(s+2*m0*(real(ac)-w)-2*(real(bc)+2*w*real(ac))+6*w*w));
    double angle=2*c1*e.iv*w*(imag(bc)+(w-m0)*imag(ac));
    double a1=r*e.dx-angle*e.dy,b1=r*e.dy+angle*e.dx;
    dy[2*i]-=a1;dy[2*i+1]-=b1;dy[2*e.j]+=a1;dy[2*e.j+1]+=b1;
   }
  }
  double W=1+2*y+2*y*y;J+=.5*log(W);
  for(int j=0;j<h;j++)v[1+j]+=dy[j]*(1+2*y)/W;
}
