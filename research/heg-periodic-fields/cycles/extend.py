from pathlib import Path
s=Path('modes/dress.cpp').read_text().replace('NP=23','NP=29')
s=s.replace('  if(c[19]||', '''  for(auto &q:this->waves){
    if(q.m>5)break;
    int z=q.m==2?0:q.m==3?1:q.m==5?2:-1;
    if(z<0||(!c[23+z]&&!c[26+z]))continue;
    C ep[2*U];
    for(int i=0;i<n;i++){
      double t=0;for(int a=0;a<D;a++)t+=x[D*i+a]*q.k[a];
      ep[i]=polar(1.,t);
    }
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
      C t=(c[26+z]+((i<m)==(j<m)?1:-1)*c[23+z])*ep[i]*conj(ep[j]);
      for(int a=0;a<D;a++){
        int p=D*i+a,r=D*j+a;
        double v=q.k[a]*imag(t);
        y[p]+=v;y[r]-=v;
        if constexpr(trace){
          B[p]-=2*k*k*q.m*v;B[r]+=2*k*k*q.m*v;
          for(int b=0;b<D;b++){
            double w=q.k[a]*q.k[b]*real(t);
            A[p][D*i+b]+=w;A[p][D*j+b]-=w;A[r][D*i+b]-=w;A[r][D*j+b]+=w;
          }
        }
      }
    }
  }
  if(c[19]||''')
Path('cycles/ext.cpp').write_text(s)
