// Gaussian scalar coordination, edge derivatives in units of displacement
 if(p[6]!=0||p[7]!=0||p[8]!=0){
   constexpr double A=-2./2.25;
   double C[128]={},J[128][D]={};
   for(auto&e:E){
       double w=e.rad=exp(A*e.rad);C[e.i]+=w;C[e.j]+=w;
       value+=w*(p[6]+w*(p[7]-2*p[8]));
   }
   for(int i=0;i<n;i++)value+=p[8]*sq(C[i]);
   for(auto&e:E){
      double w=e.rad,h=p[6]+2*((p[7]-2*p[8])*w+p[8]*(C[e.i]+C[e.j]));
      for(int a=0;a<D;a++){
          double t=A*w*e.u[a];g[e.i*D+a]+=h*t;g[e.j*D+a]-=h*t;
          if(full){J[e.i][a]+=t;J[e.j][a]-=t;}
      }
      if(full)lap+=2*h*A*w*(e.div+A*e.norm)+4*(p[7]-p[8])*sq(A*w)*e.norm;
   }
   if(full)for(int i=0;i<n;i++)for(int a=0;a<D;a++)lap+=2*p[8]*sq(J[i][a]);
 }
