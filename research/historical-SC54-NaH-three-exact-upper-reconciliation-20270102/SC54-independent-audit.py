import pathlib as P,json,hashlib,csv,tarfile,re
from fractions import Fraction as F
S=P.Path('/tmp/HEG3D-six-first-upper-prospect');U=P.Path('/tmp/Molecule30-final-registry.md');L=P.Path('/tmp/P8-Craig-odd-response-LaneA-actual-20270102/CURRENT-LOWER.csv')
def need(x,msg):
 if not x:raise AssertionError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def J(p):return json.loads(p.read_bytes())
need(git(U.read_bytes())=='606d21940417bc55caeb41ce247fddc35f6001af' and git(L.read_bytes())=='e62e795968c0c28c730a4c78d1324512d4bb8c86','current registry pins')
for p,n in [('combined_manifest.json','454c96af3091aa4649d4fb0e8b69950e3f86e5a1'),('author_manifest.json','464e422e1416c4572020f43fa8bffa648e757287')]:
 need(git((S/p).read_bytes())==n,'prior manifest');mm=J(S/p);need(all(git((S/k).read_bytes())==v for k,v in mm.items()),'all historical members')
need(len(J(S/'combined_manifest.json'))==21,'combined count')
def logs(p):
 x=(S/p).read_text().splitlines()[1:];n,z,t=map(int,x[0].split());v={int(k):int(w)for k,w in (y.split()for y in x[1:])}
 need(len(v)==len(x)-1==29 and n==12891 and z>0 and t>0,'complete moments')
 return n,z,t,v
E=J(S/'independent_inputs.json')['EXPECTED'];mom={}
for tag in ('1','05'):
 n,z,t,v=logs(tag+'projected_gmp.log');need((n,z,t,v)==logs('sc'+tag+'_grouped.log'),'prior independent signed full equality')
 e=E[tag+'projected'];need(z==int(e['Z']) and t==int(e['T']) and v=={int(k):int(w)for k,w in e['V'].items()},'independent EXPECTED')
 mom[tag]=(z,t,v,e)
# Independent directed pi (atan(1/2)+atan(1/3)=pi/4), dyadic adjacent cube.
def atan(k):
 z=sum((F((-1)**j,(2*j+1)*k**(2*j+1))for j in range(160)),F(0));return z,z+F(1,321*k**321)
x,y=atan(2),atan(3);pl=4*(x[0]+y[0]);ph=4*(x[1]+y[1])
def cube(q):
 d=1<<192;lo=0;hi=16*d
 while hi-lo>1:
  m=(lo+hi)//2
  if F(m,d)**3<=q:lo=m
  else:hi=m
 need(F(lo,d)**3<=q<=F(hi,d)**3,'cube');return F(lo,d),F(hi,d)
al=cube(72*pl)[0];ah=cube(72*ph)[1]
def mul(x,y):
 l=[a*b for a in x for b in y];return min(l),max(l)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def scale(x,q):return mul(x,(q,q))
def tick(x):return F(-(-x.numerator*10**12//x.denominator),10**12)
def energy(K,V,r):return add(scale(K,1/r**2),scale(V,1/r))
def overlap(x,y):return max(x[0],y[0])<=min(x[1],y[1])
C={}
for tag,(z,t,v,e)in mom.items():
 K=(2*pl**2*F(t,54*z)/ah**2,2*ph**2*F(t,54*z)/al**2)
 w=sum((F(a,54*z*m)for m,a in v.items()),F(0));V=add(scale((1/(ph*ah),1/(pl*al)),w),mul((F('-2.837297480'),F('-2.837297479')),(1/(2*ah),1/(2*al))))
 need(overlap(energy(K,V,F(1)if tag=='1' else F(1,2)),(F(e['lower']),F(e['upper']))),'old donor energy overlap')
 C[tag]=(K,V)
# Authenticate exact already independent HF archive logs, no extraction or archived code execution.
arc=P.Path('/tmp/SC54-migration-20270102/cid.tar.gz');need(sha(arc.read_bytes())=='242c02d6af0295961b48da9b2e7959657f40bfc38f9f64a107d85907b7be5644','HF archive')
with tarfile.open(arc,'r:gz')as t:
 for n,h in [('hf/contract54.txt','27f702afee801453d396bee347d52b9ec76abb699d09587162e57ccdc7f2bd22'),('hf/exact_54.0.5.log','ba5a91e157f9401ec31b8cb5fbee5d1d30ff2de3e7c1ca63647861b925672464'),('hf/exact_54.1.log','7def0ca9226deb44fab65a07e974f31c4950248be9d268aabc598d4956056923')]:
  need(sha(t.extractfile('./'+n).read())==h,'HF exact member '+n)
hf05=(F('3.2653294589'),F('3.265329459'));hf1=(F('0.5692447294'),F('0.5692447295'))
lo={x['instance']:x for x in csv.DictReader(L.read_text().splitlines())};rows=J(S/'SC54-archived-two-ROWS.json');need(len(rows)==2,'fixed2')
out=[]
for row,rs in zip(rows,(2,5)):
 i='HEG3D/sc_54_P_27_27_'+str(rs);b=(S/(i.split('/')[1]+'.raw')).read_bytes();x=json.loads(b);l=lo[i]
 need(x['instance_id']==row['id']==i and x['model']=='HEG3D' and x['lattice']==row['lattice']=='sc' and x['n_sites']==row['N']==54 and x['boundary']==row['boundary']=='P' and x['params']==row['params']==dict(N_dn=27,N_up=27,rs=rs,twist='Gamma'),'literal scope')
 need(sha(b)==row['sha'] and git(b)==row['git'] and len(b)==row['bytes'] and i not in set(re.findall(r'^\|\s*`?(HEG3D/[^ `|]+)',U.read_text(),re.M)),'source absence')
 need(F(l['physical_lower_exact'])==F(row['lower']) and F(l['storage_total_lower_exact'])==F(row['raw_lower'])==54*F(row['lower']) and F(l['storage_per_physical_factor'])==54 and l['proof_key']==row['lower_key'],'lower and factor')
 r=F(rs);ch={f'projected_rs{k}':energy(*v,r)for k,v in C.items()}
 ch['HF_archived_pair']=add(scale(hf1,2/r-1/r**2),scale(hf05,1/(2*r**2)-1/(2*r)))
 ticks={k:tick(v[1])for k,v in ch.items()}
 need(ticks=={k:F(v)for k,v in row['candidate_upper_physical'].items()},'three exact outward ticks')
 best=min(ch,key=lambda k:ch[k][1]);u=ticks[best]
 need(best==row['method']=='projected_rs1' and u==F(row['upper_physical']) and 54*u==F(row['upper_total']) and F(row['lower'])<=u and row['negative']==(u<0),'selected endpoint')
 out.append([i,str(u),str(54*u),row['negative']])
print(json.dumps({'status':'PASS','rows':out,'rows_sha':sha((S/'SC54-archived-two-ROWS.json').read_bytes())},sort_keys=True))
