import numpy as np, glob, re, sys
L={'0.5':3221226.0,'1':529730.0,'2':-14046.0}
pat = sys.argv[1] if len(sys.argv) > 1 else 'energy_rs{rs}_n2000_s*.log'
for rs in ['0.5','1','2']:
  v=[];e=[]
  for f in sorted(glob.glob(pat.format(rs=rs))):
    m=re.search(r'E (\S+) \+- (\S+)', open(f).read())
    if m: v.append(float(m[1])*1e6); e.append(float(m[2])*1e6); print(' ', f, round(v[-1],1), round(e[-1],1))
  if not v: continue
  v=np.array(v); w=1/np.array(e)**2; mu=(v*w).sum()/w.sum(); s=w.sum()**-0.5
  chi=((v-mu)**2*w).sum()
  print(rs,'n=%d'%len(v),'combined %.1f(%.1f)'%(mu,s),'listed',L[rs],'below %.1f = %.2f SE'%((L[rs]-mu),(L[rs]-mu)/s),'chi2/dof %.2f'%(chi/max(1,len(v)-1)))
