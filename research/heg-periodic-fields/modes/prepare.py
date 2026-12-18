from pathlib import Path
p=Path('modes')
s=Path('nodes/native.cpp').read_text().replace('NP=17','NP=23')
s=s.replace('  // Pair matrix', '''  if(c[17]||c[18])for(int a=0;a<D;a++){
    C ph[2*U];
    for(int i=0;i<n;i++)ph[i]=polar(1.,k*x[i*D+a]);
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
      int u=i*D+a,v=j*D+a;
      C e=(c[18]+(((i<m)==(j<m))?c[17]:-c[17]))*k*ph[i]*conj(ph[j]);
      y[u]+=imag(e);y[v]-=imag(e);
      if constexpr(trace){
        double w=k*real(e);A[u][u]+=w;A[v][v]+=w;A[u][v]-=w;A[v][u]-=w;
        B[u]-=2*k*k*imag(e);B[v]+=2*k*k*imag(e);
      }
    }
  }
  // Pair matrix''')
(p/'fund.cpp').write_text(s)
(p/'big.cpp').write_text(s.replace('U=13, Ld=52','U=37, Ld=148'))
if (p/'dress.h').exists():
    inv=s[s.index('  double logv=0'):s.index('  if constexpr(trace){',s.index('  logv-='))]
    s=s.replace('  // Pair matrix',(p/'dress.h').read_text().replace('// INVERSE',inv)+'\n  // Pair matrix')
    (p/'dress.cpp').write_text(s)
