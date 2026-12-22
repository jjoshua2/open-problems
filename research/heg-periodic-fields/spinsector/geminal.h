// Symmetric ket sum M_ij = sum_w f_w cos(k_w . (y_i-y_j)), both spins at half twist.
// d log det, Hessian of log det in quasiparticle coordinates, and pullback to physical x.
 double geminal(const double*y,double*g,double&lap,double&sign){
    constexpr int m=32; double A[m][m],I[m][m]={},d[2][m][m],dd[3][m][m];
    double s[64][32],c[64][32],f[32];
    for(int q=0;q<32;q++){
       f[q]=q<16?1.:p[101+(q==16?0:q<19?1:q<24?2:3)];
       if(f[q]==0.)continue;
       for(int i=0;i<64;i++){
          double u=site[2*q]*y[2*i]+site[2*q+1]*y[2*i+1];
          s[i][q]=sin(u);c[i][q]=cos(u);
       }
    }
    for(int i=0;i<m;i++)for(int j=0;j<m;j++){
       int b=j+m;double a=0,u=0,v=0,w=0,x=0,z=0;
       for(int q=0;q<32;q++)if(f[q]!=0.){
           double r=f[q]*(c[i][q]*c[b][q]+s[i][q]*s[b][q]);
           double t=f[q]*(c[i][q]*s[b][q]-s[i][q]*c[b][q]);
           double h=site[2*q],l=site[2*q+1];a+=r;u+=h*t;v+=l*t;
           if(full){w-=h*h*r;x-=h*l*r;z-=l*l*r;}
       }
       A[i][j]=a;d[0][i][j]=u;d[1][i][j]=v;
       if(full){dd[0][i][j]=w;dd[1][i][j]=x;dd[2][i][j]=z;}
    }
    for(int i=0;i<m;i++)I[i][i]=1;
    double logabs=0;
    for(int i=0;i<m;i++){
        int u=i;for(int j=i+1;j<m;j++)if(abs(A[j][i])>abs(A[u][i]))u=j;
        if(i!=u){swap(A[u],A[i]);swap(I[u],I[i]);sign=-sign;}
        double z=A[i][i];if(abs(z)<1.e-90){sign=0;return -INFINITY;}
        logabs+=log(abs(z));sign*=copysign(1.,z);
        for(int j=0;j<m;j++){A[i][j]/=z;I[i][j]/=z;}
        for(int k=0;k<m;k++)if(i!=k){
            double t=A[k][i];for(int j=0;j<m;j++){A[k][j]-=t*A[i][j];I[k][j]-=t*I[i][j];}
        }
    }
    double F[128][m]={};
    for(int i=0;i<m;i++)for(int j=0;j<m;j++)for(int a=0;a<2;a++){
        double l=d[a][i][j];
        if(full)for(int k=0;k<m;k++){
           F[2*i+a][k]+=l*I[j][k];F[2*(m+j)+a][k]-=l*I[k][i];
        }else{F[2*i+a][i]+=l*I[j][i];F[2*(m+j)+a][j]-=l*I[j][i];}
    }
    for(int i=0;i<128;i++){
       double h=F[i][i/2%m];
       for(int k=0;k<128;k++)g[k]+=h*A0[i][k];
       if(!full)continue;
       lap+=h*B0[i];
       for(int j=0;j<=i;j++){
          int a=i/2%m,b=j/2%m,alpha=i%2,beta=j%2;
          double z;
          if(i>=64&&j<64){
              z=-dd[alpha+beta][b][a];
              for(int k=0;k<m;k++)z+=F[j][k]*d[alpha][k][a];
              z*=I[a][b];
          }else{
              z=-F[i][b]*F[j][a];
              if(a==b)for(int k=0;k<m;k++)z+=i>=64?dd[alpha+beta][k][a]*I[a][k]:dd[alpha+beta][a][k]*I[k][a];
          }
          double w=0.;for(int k=0;k<128;k++)w+=A0[i][k]*A0[j][k];
          lap+=(i==j?1.:2.)*z*w;
       }
    }
    return logabs;
 }
