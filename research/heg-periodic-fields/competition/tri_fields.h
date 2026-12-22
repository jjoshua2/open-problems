    // 0..72 previous Jastrow, 73..88 polynomial flow, 89..94 mixed amplitude,
    // 95..97 mixed flow, 98 centering constant, 99 number of up spins.
    if(feat)fill_n(feat,25*(h+1),0.);
    double y[128];copy_n(x,h,y);fill_n(B0,h,0.);
    for(int l=0;l<h;l++){fill_n(A0[l],h,0.);A0[l][l]=1.;}
    struct Edge {int i,j;double v[2],w[3],q[3],r[3],t;};
    static thread_local vector<Edge> edges;
    edges.clear();
    double S[64][3][2]={},J[64][3][2][2]={};
    double rc=p[100];
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
      double v[2],t=this->delta(x+2*i,x+2*j,v);
      if(t>=36)continue;
      double d=sqrt(t),a=0,b=0,c=0;
      if(d<rc){
         auto z=p+73+8*((i<up)!=(j<up));
         for(int l=7;l>=0;l--){c=c*d+2*b;b=b*d+a;a=a*d+z[l];}
         double u=d-rc;c=u*(6*a+u*(6*b+u*c));b=u*u*(3*a+u*b)/d;a*=u*u*u;
      }
      edges.emplace_back();auto&e=edges.back();e.i=i;e.j=j;e.t=t;copy_n(v,2,e.v);
      double G=exp(-t),R=sqrt(t+.09),f=2.5/(1+2.5*R),P=sq(3.5/(1+2.5*R))/R,A=-2*f/R-1/sq(R);
      double B=A*A+2/sq(sq(R))+2*f*(f+1/R)/sq(R);
      // Derivatives with respect to t/2.
      double z=t/36,w=1-sq(sq(z)),l=-8*z*z*z/36,u=-48*z*z/sq(36.);
      double W=w*w*w,Q=3*w*w*l,T=3*w*(2*l*l+w*u);
      double raw[]={G,t*G,P},q[]={-2*G,2*G*(1-t),P*A},r[]={4*G,4*G*(t-2),P*B};
      double tr=full&&d<rc?2*(c+3*b):0.;
      for(int k=0;k<3;k++){
         e.w[k]=W*raw[k];e.q[k]=W*q[k]+Q*raw[k];
         e.r[k]=W*r[k]+2*Q*q[k]+T*raw[k];
         a+=p[95+k]*e.w[k];b+=p[95+k]*e.q[k];tr+=2*p[95+k]*(4*e.q[k]+t*e.r[k]);
      }
      for(int x=0;x<2;x++){
         int I=2*i+x,K=2*j+x;
         y[I]+=a*v[x];y[K]-=a*v[x];B0[I]+=tr*v[x];B0[K]-=tr*v[x];
         for(int h=0;h<2;h++){
            double l=(x==h?a:0)+b*v[x]*v[h];
            A0[I][2*i+h]+=l;A0[K][2*j+h]+=l;A0[K][2*i+h]-=l;A0[I][2*j+h]-=l;
         }
         for(int k=0;k<3;k++){
            S[i][k][x]+=v[x]*e.w[k];S[j][k][x]-=v[x]*e.w[k];
            if(full)for(int h=0;h<2;h++){
               double l=(x==h?e.w[k]:0)+e.q[k]*v[x]*v[h];
               J[i][k][x][h]+=l;J[j][k][x][h]+=l;
            }
         }
      }
    }
    double z=det(y,0,g,lap,sign,p[0]);z+=det(y,1,g,lap,sign,p[0]);
    if(!sign)return -INFINITY;
    double Z[6]={},D1[128]={},D2=0.;
    int X[]={0,1,2,0,0,1},Y[]={0,1,2,1,2,2};
    for(int k=0;k<6;k++){
        int a=X[k],b=Y[k];
        for(int i=0;i<n;i++)for(int h=0;h<2;h++){
           Z[k]+=S[i][a][h]*S[i][b][h];
           if(full)for(int l=0;l<2;l++)D2+=2*p[89+k]*J[i][a][h][l]*J[i][b][h][l];
        }
    }
    for(auto&e:edges){
       int i=e.i,j=e.j;double t=e.t,U[3][2],V[3];
       for(int a=0;a<3;a++){
          for(int h=0;h<2;h++)U[a][h]=S[i][a][h]-S[j][a][h]-2*e.w[a]*e.v[h];
          V[a]=U[a][0]*e.v[0]+U[a][1]*e.v[1];
       }
       for(int k=0;k<6;k++){
          int a=X[k],b=Y[k];double l=p[89+k];
          Z[k]-=2*t*e.w[a]*e.w[b];
          double q=V[a]*e.q[b]+V[b]*e.q[a];
          for(int h=0;h<2;h++){
             double v=U[a][h]*e.w[b]+U[b][h]*e.w[a]+q*e.v[h];
             D1[2*i+h]+=l*v;D1[2*j+h]-=l*v;
             if(feat){double*F=feat+(19+k)*129;F[1+2*i+h]+=v;F[1+2*j+h]-=v;}
          }
          if(full)D2+=l*(2*(4*q+t*(V[a]*e.r[b]+V[b]*e.r[a]))-4*(2*e.w[a]*e.w[b]+t*(e.w[a]*e.q[b]+e.q[a]*e.w[b]+t*e.q[a]*e.q[b])));
       }
    }
    double v0=p[98];for(int k=0;k<6;k++)v0+=p[89+k]*Z[k];
    if(feat)for(int k=0;k<6;k++)feat[(19+k)*129]=Z[k];
    double slope=1/sqrt(1+v0*v0),gs=0.;
    for(int i=0;i<h;i++){g[i]+=slope*D1[i];gs+=sq(D1[i]);}
    lap+=slope*(D2-v0*gs*sq(slope));z+=asinh(v0);
