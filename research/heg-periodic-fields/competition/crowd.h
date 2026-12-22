// Add a sum w + b sum w^2 + c sum_i [(sum_j w)^2 - sum_j w^2] inside the outer gate.
// Reuse Padé Jacobians. Each edge derivative is with respect to a single displacement.
 if(p[6]!=0||p[7]!=0||p[8]!=0){
   double C[128]={},J[128][D]={};
   for(auto&e:E){
       double w=e.norm*sq(e.f[2]);C[e.i]+=w;C[e.j]+=w;
       value+=w*(p[6]+w*(p[7]-2*p[8]));
   }
   for(int i=0;i<n;i++)value+=p[8]*sq(C[i]);
   for(auto&e:E){
      double f=e.f[2],df=e.df[2],u=e.norm;
      double h=p[6]+2*((p[7]-2*p[8])*u*f*f+p[8]*(C[e.i]+C[e.j]));
      double norm=0.,l=0.;
      for(int a=0;a<D;a++){
          double w=2*e.u[a]*f*(df*u+f*e.v[a]);
          g[e.i*D+a]+=h*w;g[e.j*D+a]-=h*w;
          if(full){
              norm+=w*w;J[e.i][a]+=w;J[e.j][a]-=w;
              l+=4*f*df*sq(e.u[a])*e.v[a]+f*f*(sq(e.v[a])+e.u[a]*e.r[a]);
          }
      }
      if(full)lap+=4*(h*((df*df+f*e.d2f[2])*u*u+f*df*u*e.div+l)+(p[7]-p[8])*norm);
   }
   if(full)for(int i=0;i<n;i++)for(int a=0;a<D;a++)lap+=2*p[8]*sq(J[i][a]);
 }
