import json,sys,hashlib
from fractions import Fraction as F
d=json.load(sys.stdin);x=d['new'];a=d['ablation']
assert x['margins']==a['margins']==125 and x['minmargin']>0 and a['minmargin']>0
for m in d['metadata']:
 b=m['raw'].encode();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==m['sha']
 z=json.loads(b);n=F(m['n']);U=m.get('U',8)
 assert z['model']=='Hubbard' and z['lattice']=='square' and z['boundary']=='TDL' and z['n_sites']=='inf'
 assert F(str(z['params']['n']))==n and F(str(z['params']['U']))==U and set(z['params'])=={'n','U'}
key=lambda n,U:'Hubbard/square_inf_'+str(float(n))+'_'+str(U)
prior={}
for l in d['registry_rows']:
 col=[s.strip()for s in l.split('|') if s.strip()]
 if not col:continue
 ID=col[0];v=F(col[1].split('=')[0].strip().replace('−','-'));prior[ID]=max(v,prior.get(ID,v))
out=[]
for r in x['rows']:
 n=F(r['n']);v=F(r['lower']);ID=key(n,8);p=prior[ID];g=v-p
 out.append(dict(id=ID,method='direct',lower=str(v),prior=str(p),gain=str(g),strict=g>0))
 if n==F('3/5'):
  K=F('-1437416399/1000000000');L=(K+v)/2;ID=key(n,4);p=prior[ID];assert L>p
  out.append(dict(id=ID,method='U0/U8 exact concavity',lower=str(L),prior=str(p),gain=str(L-p),strict=True))
  av=F(next(r['lower']for r in a['rows']if r['n']=='3/5'));assert v>av
  print('matched bounded old-only ablation',str(av),'new delta',str(v-av))
assert sum(z['strict']for z in out)==2
print(json.dumps(out,indent=2))
