import json,sys,hashlib
from fractions import Fraction as F
d=json.load(sys.stdin)
ids={}
for m in d['metadata']:
 raw=m['raw'].encode();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==m['sha']
 z=json.loads(raw);n=F(m['n']);U=m['U'];assert z['model']=='Hubbard' and z['lattice']=='square' and z['boundary']=='TDL' and z['n_sites']=='inf'
 assert set(z['params'])=={'U','n'} and F(str(z['params']['n']))==n and F(str(z['params']['U']))==U
 ids[n,U]=z['instance_id']
prior={}
for l in d['registry_rows']:
 col=[s.strip()for s in l.split('|')if s.strip()]
 v=F(col[1].split('=')[0].strip().replace('−','-'));prior[col[0]]=max(v,prior.get(col[0],v))
for i,x in enumerate(d['results']):
 assert x['margins']==125 and x['minmargin']>0
 print('candidate',i, 'U',x['U'])
 for r in x['rows']:
  n=F(r['n']);U=x['U'];v=F(r['lower'])
  if (n,U)not in ids:
   print(n,'not actual at U=',U,str(v));continue
  ID=ids[n,U];p=prior[ID];comp=max(p,F(d['pending_chord']))if (n,U)==(F('3/5'),4)else p
  print(json.dumps(dict(id=ID,lower=str(v),prior=str(p),strongest_comparator=str(comp),gain=str(v-comp),strict=v>comp)))
  if v>comp:
   if i==0:assert (n,U)==(F('1/2'),4)
   if i==1:assert (n,U)==(F('3/5'),4)
   if i==2:assert (n,U)==(F('7/8'),2)
