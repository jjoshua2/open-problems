  if(c[19]||c[20]||c[21]||c[22]){
    // Occupied orbital dressing. Derivatives are in original spacing coordinates.
    // Sum over +/- G as two real coefficients per half shell.
    double Mx[U][2*U]={},Lx[U][U]={},Gx[U][U][Ld]={};
    C ep[20][2*U],rc0[20]={},rs0[20]={};
    int ng=0;
    for(auto &w:this->waves){
      if(w.m>4)break;
      for(int i=0;i<n;i++){
        double p=0;for(int b=0;b<D;b++)p+=x[i*D+b]*w.k[b];
        C u=ep[ng][i]=polar(1.,p);
        rc0[ng]+=u;rs0[ng]+=(i<m?u:-u);
      }
      ng++;
    }
    int last=0,idx=-1;
    for(int a=-1;;a++){
      Wave w={};if(a>=0)w=this->waves[a];
      double coeff=a<0?1.:2.;
      if(a>=m/2){
        if(last!=w.m){idx++;last=w.m;}
        if(idx>=3)break;
        coeff*=c[14+idx];if(!coeff)continue;
      }
      C phi[2*U],lp[2*U],grad[2*U][Ld];
      for(int i=0;i<n;i++){
        phi[i]=1.;
        if constexpr(trace){lp[i]=0.;fill(grad[i],grad[i]+h,0.);}
      }
      if(a<m/2)for(int z=0;z<ng;z++){
        const auto &q=this->waves[z];int dot=0;
        for(int b=0;b<D;b++)dot+=q.a[b]*w.a[b];
        double W[2][2];
        for(int t=0;t<2;t++){
          int de=q.m+(t?-2:2)*dot;
          bool ext=w.m+de>(D==3?1:4);
          double f=exp(-.06*k*k*q.m)/(.5*k*k*de+.4);
          W[t][0]=f*(c[19]+(ext?c[20]:0))+(ext&&q.m==1&&dot==0?c[22]:0);
          W[t][1]=ext?f*c[21]:0;
        }
        if(!(W[0][0]||W[0][1]||W[1][0]||W[1][1]))continue;
        for(int i=0;i<n;i++){
          double s=i<m?1.:-1.;
          C p=ep[z][i],u=p*conj(rc0[z])-1.,v=s*p*conj(rs0[z])-1.;
          C plus=u*W[0][0]+v*W[0][1],minus=conj(u)*W[1][0]+conj(v)*W[1][1];
          phi[i]+=plus+minus;
          if constexpr(trace){
            lp[i]-=2*k*k*q.m*(plus+minus);
            for(int j=0;j<n;j++){
              C l;
              if(i==j)l=plus-minus;
              else{
                C t=p*conj(ep[z][j]);double b=(j<m?s:-s);
                l=conj(t)*(W[1][0]+b*W[1][1])-t*(W[0][0]+b*W[0][1]);
              }
              for(int b=0;b<D;b++)grad[i][D*j+b]+=C(-imag(l),real(l))*q.k[b];
            }
          }
        }
      }
      for(int i=0;i<n;i++){
        double t=0;for(int b=0;b<D;b++)t+=y[i*D+b]*w.k[b];
        C phase=polar(1.,t),ip=C(-imag(phi[i]),real(phi[i]));
        if constexpr(trace){
          double v=0,s=0;C cross=0;
          for(int b=0;b<D;b++)v+=B[i*D+b]*w.k[b];
          for(int r=0;r<h;r++){
            double q=0;for(int b=0;b<D;b++)q+=A[i*D+b][r]*w.k[b];
            cross+=q*grad[i][r];s+=q*q;grad[i][r]=phase*(grad[i][r]+ip*q);
          }
          lp[i]=phase*(lp[i]+v*ip-s*phi[i]+C(-2*imag(cross),2*real(cross)));
        }
        phi[i]*=phase;
      }
      for(int i=0;i<m;i++)for(int j=0;j<m;j++){
        int l=m+j;Mx[i][j]+=coeff*real(phi[i]*conj(phi[l]));
        if constexpr(trace){
          double s=0;
          for(int r=0;r<h;r++){
            Gx[i][j][r]+=coeff*real(grad[i][r]*conj(phi[l])+phi[i]*conj(grad[l][r]));
            s+=real(grad[i][r]*conj(grad[l][r]));
          }
          Lx[i][j]+=coeff*(real(lp[i]*conj(phi[l])+phi[i]*conj(lp[l]))+2*s);
        }
      }
    }
    for(int i=0;i<m;i++)Mx[i][i+m]=1;
    // INVERSE
    if constexpr(trace){
      double Hx[U][U][Ld]={},lap=0.;
      fill(out+3,out+3+h,0.);
      for(int i=0;i<m;i++)for(int j=0;j<m;j++){
        lap+=Mx[j][m+i]*Lx[i][j];
        for(int l=0;l<m;l++)for(int r=0;r<h;r++)Hx[i][l][r]+=Gx[i][j][r]*Mx[j][m+l];
      }
      for(int i=0;i<m;i++)for(int r=0;r<h;r++){
        out[3+r]+=Hx[i][i][r];
        for(int j=0;j<m;j++)lap-=Hx[i][j][r]*Hx[j][i][r];
      }
      out[0]=logv;out[1]=sgn;out[2]=lap;
    }
    return logv;
  }
