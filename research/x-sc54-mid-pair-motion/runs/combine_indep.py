import numpy as np, glob, re
L={5:-79090.0,10:-54448.0,20:-32052.4}
for rs,ks in ((5,(0,1,2)),(10,(1,2)),(20,(1,2))):
  for k in ks:
    out=[]
    for tag,pat in (('20k','n20000'),('4k','n4000'),('all','')):
      v=[];e=[]
      for f in sorted(glob.glob(f'energy_step{k}_rs{rs}_n*_s*.log')):
        if pat and pat not in f: continue
        m=re.search(r'E (\S+) \+- (\S+) var.*spread (\S+)', open(f).read())
        if m: v.append(float(m[1])*1e6); e.append(float(m[2])*1e6)
        if tag=='all' and m: print('   ',f, round(v[-1],1), round(e[-1],1), 'spread', m[3])
      v=np.array(v); w=1/np.array(e)**2; mu=(v*w).sum()/w.sum(); s=w.sum()**-0.5
      out.append(f'{tag}: {mu:.1f}({s:.1f}) vs listed {mu-L[rs]:+.1f} = {(mu-L[rs])/np.hypot(s, {5:2,10:1,20:0.5}[rs]):+.1f} SE')
    print(f'rs {rs} step {k}:', ' | '.join(out))
