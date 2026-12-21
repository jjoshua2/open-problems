// Field and exact first derivatives and Laplacian in rs units. Insert in det.
for(int field=0;field<4;field++){
 double coeff=c[23+field];if(!coeff)continue;
 double beta=-.5/sq(field<2?.95:1.35);
 struct Edge{
  int i,j;double tag,q[D],g[D][D],lap[D];
  double T[D][D],dT[D][D][D],lapT[D][D];
 };
 Edge edges[U*(2*U-1)];int ne=0;
 struct Row{double v[D][D],grad[D][D][Ld],lap[D][D];};
 Row R[2*U]={};
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
  Edge &e=edges[ne++];e.i=i;e.j=j;
  double sign=e.tag=(field%2&&(i<m)!=(j<m))?-1.:1.;
  double t=0,ss=0,tr=0,s[D],f[D],l[D];
  for(int a=0;a<D;a++){
   double r=k*(x[i*D+a]-x[j*D+a]),sn=sin(r),cs=cos(r),v=1-cs,p=1+v/3+2*v*v/15,z=1./3+4*v/15;
   t+=v*(1+v/6+2*v*v/45)/(k*k);s[a]=sn*p/k;
   f[a]=cs*p+sn*sn*z;l[a]=k*sn*(-p+3*cs*z+sn*sn*4/15);
   ss+=sq(s[a]);tr+=f[a];
  }
  double g=exp(beta*t);
  for(int a=0;a<D;a++){
   e.q[a]=g*s[a];
   if constexpr(trace){
    for(int b=0;b<D;b++)e.g[a][b]=g*((a==b?f[a]:0)+beta*s[a]*s[b]);
    e.lap[a]=2*g*(s[a]*(beta*tr+beta*beta*ss)+2*beta*f[a]*s[a]+l[a]);
   }
  }
  double norm2=0,der[D]={},lap=0;
  for(int a=0;a<D;a++){
   norm2+=sq(e.q[a])/D;
   if constexpr(trace){
    lap+=2*e.q[a]*e.lap[a]/D;
    for(int t=0;t<D;t++){der[t]+=2*e.q[a]*e.g[a][t]/D;lap+=4*sq(e.g[a][t])/D;}
   }
  }
  for(int a=0;a<D;a++)for(int b=0;b<D;b++){
   double v=e.T[a][b]=sign*(e.q[a]*e.q[b]-(a==b?norm2:0));
   R[i].v[a][b]+=v;R[j].v[a][b]+=v;
   if constexpr(trace){
    double w=e.q[a]*e.lap[b]+e.q[b]*e.lap[a]-(a==b?lap:0);
    for(int t=0;t<D;t++){
     w+=4*e.g[a][t]*e.g[b][t];
     double z=e.dT[a][b][t]=sign*(e.q[a]*e.g[b][t]+e.q[b]*e.g[a][t]-(a==b?der[t]:0));
     for(int end:{i,j}){R[end].grad[a][b][D*i+t]+=z;R[end].grad[a][b][D*j+t]-=z;}
    }
    e.lapT[a][b]=w*sign;
    R[i].lap[a][b]+=w*sign;R[j].lap[a][b]+=w*sign;
   }
  }
 }
 for(int l=0;l<ne;l++){
  auto &e=edges[l];int i=e.i,j=e.j;
  double scale=coeff*e.tag;
  for(int a=0;a<D;a++){
   int I=i*D+a,J=j*D+a;
   double v=0,lap=0,gr[Ld]={};
   for(int b=0;b<D;b++){
    double T=R[i].v[a][b]+R[j].v[a][b]-2*e.T[a][b];
    v+=T*e.q[b];
    if constexpr(trace){
     lap+=T*e.lap[b]+e.q[b]*(R[i].lap[a][b]+R[j].lap[a][b]-2*e.lapT[a][b]);
     auto p=R[i].grad[a][b],q=R[j].grad[a][b];
     for(int u=0;u<h;u++)gr[u]+=e.q[b]*(p[u]+q[u]);
     for(int t=0;t<D;t++){
      int h1=i*D+t,h2=j*D+t;
      double diff=e.dT[a][b][t],z=T*e.g[b][t]-2*e.q[b]*diff;
      gr[h1]+=z;gr[h2]-=z;
      lap+=2*e.g[b][t]*(p[h1]+q[h1]-p[h2]-q[h2]-4*diff);
     }
    }
   }
   y[I]+=scale*v;y[J]-=scale*v;
   if constexpr(trace){
    B[I]+=scale*lap;B[J]-=scale*lap;
    for(int u=0;u<h;u++){A[I][u]+=scale*gr[u];A[J][u]-=scale*gr[u];}
   }
  }
 }
}
