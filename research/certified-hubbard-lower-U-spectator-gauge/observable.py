import json,sys,hashlib
from fractions import Fraction as F
d=json.load(sys.stdin)
for m in d['meta_extra']:
 b=m['raw'].encode();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==m['sha']
 z=json.loads(b);n,U=m['id'].split('_')
 assert z['model']=='Hubbard' and z['lattice']=='square' and z['boundary']=='TDL' and z['n_sites']=='inf' and F(str(z['params']['n']))==F(n)==F('7/8') and F(str(z['params']['U']))==F(U)
L={0:F('-401942889/250000000')}
for l in d['registry_875']:
 c=[x.strip()for x in l.split('|')if x.strip()];u=int(c[0].rsplit('_',1)[-1]);v=F(c[1].split('=')[0].strip().replace('−','-'));L[u]=max(v,L.get(u,v))
# deterministic verified upper latest, not nominal extrapolated.
E=F('-537201893/1000000000')
assert any('-537201893/1000000000' in l and l.startswith('| Hubbard/square_inf_0.875_12')for l in d['registry_875'])
old={u:(E-v)/(12-u)for u,v in L.items()if u<12}
v=F(next(r['lower']for r in d['results'][2]['rows']if r['n']=='7/8'))
new=(E-v)/10;p=min(old.values());assert 0<new<p
n=F('7/8')
print('all prior lower-coupling secant D caps', {u:str(v)for u,v in old.items()})
print('prior exact recombined D upper',str(p),float(p),'new',str(new),float(new),'gain',str(p-new),float(p-new))
print('average site charge variance about total density (not connected macroscopic order)',str(n-n*n+2*new),float(n-n*n+2*new))
print('single occupancy lower',str(n-2*new),float(n-2*new))
