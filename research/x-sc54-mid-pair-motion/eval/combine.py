import numpy as np, glob, re, sys
L={'5':-79090.0,'10':-54448.0,'20':-32052.4}
pat = sys.argv[1]
for rs in ['5','10','20']:
  v=[];e=[]
  for f in sorted(glob.glob(pat.format(rs=rs))):
    m=re.search(r'E (\S+) \+- (\S+)', open(f).read())
    if m: v.append(float(m[1])*1e6); e.append(float(m[2])*1e6); print(' ', f.split('/')[-1], round(v[-1],1), round(e[-1],1))
  if not v: continue
  v=np.array(v); w=1/np.array(e)**2; mu=(v*w).sum()/w.sum(); s=w.sum()**-0.5
  chi=((v-mu)**2*w).sum()
  print(rs,'n=%d'%len(v),'combined %.1f(%.1f)'%(mu,s),'listed',L[rs],'vs listed %+.1f = %+.2f SE'%((mu-L[rs]),(mu-L[rs])/s),'chi2/dof %.2f'%(chi/max(1,len(v)-1)))
