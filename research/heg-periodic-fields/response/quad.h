// Distinct degree-two solid harmonics. Accumulators G and trace use bond units.
template<int D, class Edge> double quadrupole(int n,const Edge *edges,int count,const double *p,double*G,double&trace,bool full){
 constexpr int B=4;
 double A[B][B],sum[128][B][D][D]={},jac[128][B][D][D][D],value=0.;int m=0;
 for(int i=0;i<B;i++)for(int j=0;j<=i;j++)A[i][j]=A[j][i]=p[m++]*(i==j?1.:.5);
 if(full)std::fill_n(&jac[0][0][0][0][0],n*B*D*D*D,0.);
 for(int l=0;l<count;l++){
    auto&e=edges[l];int i=e.i,j=e.j;auto u=e.u;
    for(int a=0;a<D;a++)for(int b=0;b<D;b++){
       double s=u[a]*u[b]-(a==b?e.t/D:0.);
       for(int k=0;k<B;k++){
          double v=e.w[k]*s;sum[i][k][a][b]+=v;sum[j][k][a][b]+=v;
       }
       if(full)for(int c=0;c<D;c++){
          double t=(a==c?u[b]:0.)+(b==c?u[a]:0.)-(a==b?2*u[c]/D:0.);
          double v[B];
          for(int k=0;k<B;k++){
             v[k]=2*e.q[k]*u[c]*s+e.w[k]*t;
             jac[i][k][a][b][c]+=v[k];jac[j][k][a][b][c]-=v[k];
          }
          // Remove both self-contractions. Only distinct bonds at a shared center survive.
          for(int k=0;k<B;k++)for(int t=0;t<B;t++)trace-=4*A[k][t]*v[k]*v[t];
       }
    }
 }
 if(full)for(int i=0;i<n;i++)for(int k=0;k<B;k++)for(int m=0;m<B;m++){
   double t=0.;
   for(int a=0;a<D;a++)for(int b=0;b<D;b++)for(int c=0;c<D;c++)t+=jac[i][k][a][b][c]*jac[i][m][a][b][c];
   trace+=2*A[k][m]*t;
 }
 for(int l=0;l<count;l++){
    auto&e=edges[l];int i=e.i,j=e.j;auto u=e.u;double delta[D]={};
    for(int m=0;m<B;m++){
        double c=0.,v[D]={},w=0.,q=0.,r=0.;
        for(int k=0;k<B;k++){w+=A[m][k]*e.w[k];q+=A[m][k]*e.q[k];r+=A[m][k]*e.r[k];}
        for(int a=0;a<D;a++)for(int b=0;b<D;b++){
           double y=sum[i][m][a][b]+sum[j][m][a][b]-2*e.w[m]*(u[a]*u[b]-(a==b?e.t/D:0.));
           v[a]+=y*u[b];
        }
        for(int a=0;a<D;a++)c+=v[a]*u[a];
        value+=w*c;
        for(int a=0;a<D;a++)delta[a]+=4*(w*v[a]+q*c*u[a]);
        if(full)trace+=4*c*((2*D+8)*q+4*e.t*r);
    }
    for(int a=0;a<D;a++){G[i*D+a]+=delta[a];G[j*D+a]-=delta[a];}
 }
 return value;
}
