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
# Share the two lowest phases with the original order-2 square amplitude.
s=Path('wave/fast.cpp').read_text()
s=s[:s.index('// Fixed symmetric')]
s=s.replace('Value<3>g(14,7,r,p);','Value<2>g(74,37,r,p);').replace('constexpr int h=42;','constexpr int h=148;')
s=s.replace('  for(int off:{0,u})','''  for(int a=0;a<D;a++){
    C rho=0;
    for(int i=0;i<n;i++)rho+=ph[i][a][3];
    for(int i=0;i<n;i++)y[i*D+a]+=(.01/k)*imag(ph[i][a][5]*rho);
  }
  for(int off:{0,u})''')
(p/'long.cpp').write_text(s)
s=Path('return/evaluator.py').read_text()
s=s.replace('        J=.5*xp.where','''        co,si=xp.cos(k*pos),xp.sin(k*pos)
        moved=moved+(.01/k)*(si*co.sum(0)-co*si.sum(0))
        J=.5*xp.where''')
(p/'square74.py').write_text(s[:s.index('def params_for')]+s[s.index('def angular'):])
s=Path('return/native.cpp').read_text()
s=s.replace(' for(int off:{0,u})',''' for(int a=0;a<D;a++){
    C ph[M];for(int i=0;i<n;i++)ph[i]=polar(1.,k*x[i*D+a]);
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
      int I=i*D+a,T=j*D+a;
      C e=.01*ph[i]*conj(ph[j]);
      double w=real(e);A[I][I]+=w;A[T][T]+=w;A[I][T]-=w;A[T][I]-=w;
      y[I]+=imag(e)/k;y[T]-=imag(e)/k;
      B[I]-=2*k*imag(e);B[T]+=2*k*imag(e);
    }
 }
 for(int off:{0,u})''')
(p/'mala.cpp').write_text(s)
if (p/'dress.cpp').exists():
    # Keep the original coordinates for orbital density factors. Evaluate the
    # fundamental flow in linear time from the already available Fourier phases.
    f=Path('nodes/fused.cpp').read_text()
    d=(p/'dress.cpp').read_text()
    f=f[:f.index('constexpr int U=')]+d[d.index('constexpr int U='):d.index('template<int D> void generate')]+f[f.index('template<int D> void generate'):]
    f=f.replace('  return J;', '''  for(int b=0;b<D;b++){
      C rho=0,spin=0;
      for(int i=0;i<n;i++){
        C z=ph[i][b][3];rho+=z;spin+=(i<u?z:-z);
      }
      for(int i=0;i<n;i++)pos[i*D+b]+=k*imag(ph[i][b][5]*(node[18]*rho+(i<u?node[17]:-node[17])*spin));
    }
    return J;''')
    f=f.replace('double*out)const{','double*out,const double*raw=nullptr)const{')
    f=f.replace('  for(int stage=0;stage<(nested?3:1);stage++){','  if constexpr(trace)for(int stage=0;stage<(nested?3:1);stage++){')
    f=f.replace('  if(c[17]||c[18])','  if constexpr(!trace)x=raw;\n  if constexpr(trace)if(c[17]||c[18])')
    f=f.replace('det<false>(pos,v,nullptr)','det<false>(pos,v,nullptr,x)')
    (p/'fastmode.cpp').write_text(f)
# Score the spin-balanced square determinant separately from the smooth factor.
for key,file in [('shift','mala.cpp'),('parent','../return/native.cpp')]:
    s=(p/file).read_text()
    s=s.replace(' for(int off:{0,u})',''' double amp=J,alap=lap,ag[H];copy(g,g+h,ag);
 for(int off:{0,u})''')
    i=s.index(' if(out){\n double gg')
    j=s.index(' return J;',i)
    s=s[:i]+''' if(out){
   out[0]=amp;out[1]=J-amp;out[2]=alap;out[3]=lap-alap;
   double q=0,z=0,w=0;
   for(int a=0;a<h;a++){
      q+=(g[a]-ag[a])*(g[a]-ag[a]);z+=ag[a]*(g[a]-ag[a]);w+=ag[a]*ag[a];
   }
   out[4]=q;out[5]=z;
   for(int a=0;a<h;a++)out[6+a]=ag[a];
   out[6+h]=w;
 }
 '''+s[j:]
    s=s.replace('i*(6+n*D)','i*(7+2*n*D)').replace('+6);}', '+7+n*D);}')
    (p/(key+'.cpp')).write_text(s)
