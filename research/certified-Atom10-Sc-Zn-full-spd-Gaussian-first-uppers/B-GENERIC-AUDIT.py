from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import math,json,hashlib,tarfile,io,csv,re
from functools import lru_cache
D=1<<384
def sha(b):return hashlib.sha256(b).hexdigest()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def canon(q):return (json.dumps(q,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def fl(q):return q.numerator//q.denominator
def ce(q):return -fl(-q)
def iv(q):z=F(q)*D;return fl(z),ce(z)
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def minus(x,y):return x[0]-y[1],x[1]-y[0]
def times(x,y):
 v=[F(a*b,D)for a in x for b in y];return fl(min(v)),ce(max(v))
def over(x,y):
 assert y[0]>0;v=[F(a*D,b)for a in x for b in y];return fl(min(v)),ce(max(v))
def sqrt(x):
 a,b=x;assert a>=0;l=math.isqrt(a*D);u=math.isqrt(b*D);return l,u+(u*u<b*D)
def sumiv(xs):
 z=(0,0)
 for x in xs:z=plus(z,x)
 return z
def scale(x,q):return times(x,iv(q))
def actual(v):
 a,b=map(F,v);assert a<=b;return a,b
def readiv(v):
 a,b=actual(v);return fl(a*D),ce(b*D)
def enclosed(v,x):
 a,b=actual(v);assert a<=F(x[0],D)<=F(x[1],D)<=b,(v,x)
def eqsum(v,x):
 assert actual(v)==tuple(F(a,D)for a in x)
def exact_sum(vs):
 q=[actual(v)for v in vs];return [str(sum((x[i]for x in q),F(0)))for i in (0,1)]
def pi():
 def a(q):
  s=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(160)),F(0));u=s+F(1,321*q**321);return iv(s)[0],iv(u)[1]
 return minus(scale(a(5),16),scale(a(239),4))
PI=pi()
def polys(xs):
 d={}
 for k,v in xs:d[k]=d.get(k,F(0))+F(v)
 return {k:v for k,v in d.items() if v}
def pp(p,q):return polys((tuple(a+b for a,b in zip(i,j)),x*y)for i,x in p.items()for j,y in q.items())
def bank(l):
 a=[F(x)*l for x in (1,1,1,1,F(1,16),F(1,4),F(1,4),F(1,4),F(1,4),F(1,4))];c=F(3,2)/(a[0]+a[4]);p=[{(0,0,0):F(1)},{(1,0,0):F(1)},{(0,1,0):F(1)},{(0,0,1):F(1)},{(2,0,0):F(1),(0,2,0):F(1),(0,0,2):F(1),(0,0,0):-c},{(1,1,0):F(1)},{(1,0,1):F(1)},{(0,1,1):F(1)},{(2,0,0):F(1),(0,2,0):F(-1)},{(0,0,2):F(2),(2,0,0):F(-1),(0,2,0):F(-1)}];return a,p
L=(0,1,1,1,0,2,2,2,2,2)
def df(k):return math.prod(range(k,0,-2))
def ang(m):
 return F(0) if any(k%2 for k in m) else F(math.prod(df(k-1)for k in m),df(sum(m)+1))
def gauss(p,A):
 return sum((c*math.prod(F(df(k-1))/(2*A)**(k//2)for k in m)for m,c in p.items()if not any(k%2 for k in m)),F(0))
def reduced(p,A,q):
 # Direct analytic angular Gamma coefficient; exact sum before one radical.
 v=F(0)
 for m,c in p.items():
  g=ang(m)
  if not g:continue
  n=sum(m)+q+3
  if n%2:
   z=(n-1)//2;v+=2*c*g*F(math.factorial(2*z),4**z*math.factorial(z))/A**z
  else:v+=2*c*g*math.factorial(n//2-1)/A**(n//2)
 if v==0:return (0,0)
 return over(iv(v),sqrt(PI if q%2 else iv(A)))
def gradient(p,a,k):
 z=[]
 for m,c in p.items():
  n=list(m)
  if n[k]:
   n[k]-=1;z.append((tuple(n),c*m[k]))
  n=list(m);n[k]+=1;z.append((tuple(n),-2*a*c))
 return polys(z)
def kinetic(p,a):
 z=sum((gauss(pp(gradient(p,a,k),gradient(p,a,k)),2*a) for k in range(3)),F(0))
 return z/(2*gauss(pp(p,p),2*a))
def pmul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 while len(c)>1 and not c[-1]:c.pop()
 return tuple(c)
def padd(a,b):
 c=[F(0)]*max(len(a),len(b))
 for i,v in enumerate(a):c[i]+=v
 for i,v in enumerate(b):c[i]+=v
 while len(c)>1 and not c[-1]:c.pop()
 return tuple(c)
def power(p,n):
 a=(F(1),)
 for _ in range(n):a=pmul(a,p)
 return a
@lru_cache(None)
def moment(m,n,A,B):
 rr=(F(1)/(2*A),-B/(2*A*(A+B)));ss=(F(1)/(2*B),-A/(2*B*(A+B)));rs=(F(0),F(1)/(2*(A+B)));z=(F(0),)
 for c in range(min(m,n)+1):
  if (m-c)%2 or (n-c)%2:continue
  i=(m-c)//2;j=(n-c)//2
  f=F(math.factorial(m)*math.factorial(n),math.factorial(c)*math.factorial(i)*math.factorial(j)*2**(i+j))
  z=padd(z,tuple(f*x for x in pmul(pmul(power(rr,i),power(ss,j)),power(rs,c))))
 return z
def eri(p,q,A,B,nm):
 s=(F(0),)
 for k,c in p.items():
  for j,d in q.items():
   x=(F(1),)
   for m,n in zip(k,j):x=pmul(x,moment(m,n,A,B))
   s=padd(s,tuple(c*d*y for y in x))
 f=sum((x/F(2*k+1)for k,x in enumerate(s)),F(0))
 return s,over(iv(2*f),times(times(iv(A*B),sqrt(iv(A+B))),times(sqrt(PI),nm)))
def check_row(r,v,coeff):
 p=v['proof'];a,m=bank(F(1));assert [F(x)for x in p['base_exponents']]==a
 assert [{tuple(k):F(c)for k,c in z}for z in p['polynomials']]==m
 enclosed(p['pi_interval'],PI);G=p['gram'];nn=[]
 for i in range(10):
  for j in range(10):enclosed(G[i][j],reduced(pp(m[i],m[j]),a[i]+a[j],0))
  nn.append(reduced(pp(m[i],m[i]),2*a[i],0))
 table={}
 for z,(i,j) in zip(p['eri_table'],((i,j)for i in range(10)for j in range(i,10))):
  assert(z['i'],z['j'])==(i,j)
  norm=times(nn[i],nn[j]);J,jv=eri(pp(m[i],m[i]),pp(m[j],m[j]),2*a[i],2*a[j],norm);prod=pp(m[i],m[j]);K,kv=eri(prod,prod,a[i]+a[j],a[i]+a[j],norm)
  assert list(map(F,z['J_poly']))==list(J) and list(map(F,z['K_poly']))==list(K)
  enclosed(z['J'],jv);enclosed(z['K'],kv);assert F(z['J'][0])>0 and F(z['K'][0])>=0;table[i,j]=z
 assert len(table)==len(p['eri_table'])==55
 o=[[s,i]for s,n in ((0,r['N_up']),(1,r['N_dn']))for i in range(n)];assert o==p['occupations']
 ps=p['pairs'];assert len(ps)==r['N']*(r['N']-1)//2 and p['same_spin_pairs']==sum(n*(n-1)//2 for n in (r['N_up'],r['N_dn']))
 for z,(i,j)in zip(ps,combinations(range(len(o)),2)):
  sa,ia=o[i];sb,ib=o[j];i2,j2=sorted((ia,ib));b=table[i2,j2];assert(z['i'],z['j'])==(i,j) and z['spatial']==[i2,j2] and z['same_spin']==(sa==sb) and z['J']==b['J'] and z['K']==(b['K'] if sa==sb else ['0','0'])
  J=actual(z['J']);K=actual(z['K']);assert actual(z['net'])==(J[0]-K[1],J[1]-K[0])
 assert p['base_pair_total']==exact_sum([z['net']for z in ps])
 for k,l in enumerate([F(1,2),F(1),F(2),F(4)]):
  c=p['candidates'][k];assert c['index']==k and F(c['lambda'])==l;a,m=bank(l);h=c['one_body'];nd=[]
  for i in range(10):
   for j in range(10):enclosed(c['gram'][i][j],reduced(pp(m[i],m[j]),a[i]+a[j],0))
   nd.append(reduced(pp(m[i],m[i]),2*a[i],0))
  for i,z in enumerate(h):
   assert z['i']==i and z['l']==L[i] and F(z['a'])==a[i]
   enclosed(z['kinetic'],iv(kinetic(m[i],a[i])));nuc=scale(over(reduced(pp(m[i],m[i]),2*a[i],-1),nd[i]),-(r['Z']-10));enclosed(z['nuclear'],nuc)
   assert len(z['terms'])==len(coeff)==8
   for q,(ch,n,b,e)in zip(z['terms'],coeff):
    assert (q['channel'],q['n'],F(q['beta']),F(q['coefficient']))==(ch,n,b,e);active=ch=='ul' or ch=='s' and L[i]==0 or ch=='p' and L[i]==1;assert q['active']==active
    vv=scale(over(reduced(pp(m[i],m[i]),2*a[i]+b,n-2),nd[i]),e) if active else (0,0)
    enclosed(q['value'],vv)
   assert z['total']==exact_sum([z['kinetic'],z['nuclear']]+[q['value']for q in z['terms']])
  assert c['one_body_total']==exact_sum([h[i]['total']for s,i in o])
  # Verify B's own directed 256 product exactly from stored base pair enclosure.
  DD=1<<256;sq=math.isqrt((l*DD*DD).numerator//(l*DD*DD).denominator);sr=(F(sq,DD),F(sq+(F(sq*sq,DD*DD)<l),DD));B=actual(p['base_pair_total']);vals=[x*y for x in B for y in sr];expect=(F(fl(min(vals)*DD),DD),F(ce(max(vals)*DD),DD))
  assert actual(c['pair_total'])==expect
  assert c['interval']==exact_sum([c['one_body_total'],c['pair_total']]);lo,hi=actual(c['interval']);assert 0<=hi-lo<=F(1,10**8) and F(c['upper'])==F(ce(hi*10**10),10**10)
 j=min(range(4),key=lambda i:F(p['candidates'][i]['upper']));assert p['selected_index']==j and v['upper_physical']==v['upper_total']==p['candidates'][j]['upper'] and v['negative']==(F(v['upper_total'])<0) and v['status']=='PASS'
 print('checked',r['id'],'55 J/K, 400 Gram, 40 orbital ledgers,',len(ps),'base pair records,4 candidates')

p=Path('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-LaneB-actual-20270102')
R=Path('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-root-native-20270102/B')
P=Path('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-parent-direct-20270102')
C='0195d9e0968dbfde756df16784270fe75b620b46';AUD='f5d1f0fe54711e41fa1562c5ca56c4679eaa0be704fd90f3495577d156105090'
def J(n):return json.loads(n.read_bytes())
def H(n):return sha(n.read_bytes())
def manifest(n,count):
 b=n.read_bytes();d={}
 for l in b.decode().splitlines():
  h,k=l.split('  ',1);assert re.fullmatch('[0-9a-f]{64}',h) and not '/'in k and k not in d;d[k]=h
 assert len(d)==count and b==''.join(d[k]+'  '+k+'\n'for k in sorted(d)).encode()
 for k,h in d.items():assert H(p/k)==h
 return d
m=manifest(p/'GENERIC-FINAL.sha256',56);s=manifest(p/'PRELOCK-GENERIC.sha256',48)
assert set(m)==set(s)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC.json','GENERIC-PILOT.json','GENERIC-monitor.json','GENERIC-root-receipt.json'}
assert set(x.name for x in p.iterdir())==set(m)|{'GENERIC-FINAL.sha256'}
common={k:v for k,v in s.items()if k not in ('checker.py','SOURCE-REVIEW.md','OWNERSHIP.json')};assert len(common)==45 and sha(''.join(common[k]+'  '+k+'\n'for k in sorted(common)).encode())=='4b198e2c3f64c9944b3095fd4d638989e6a9e4892892f743370a264f7953cc7a'
a=J(p/'AUTH-GENERIC.json');n=J(R/'GENERIC-NATIVE.json');rr=J(p/'GENERIC-root-receipt.json');t=J(P/'B-GENERIC-DIRECT-NATIVE.json');actor=J(R/'GENERIC-ACTOR-OBSERVED.json')
assert a['claim_commit']==C and a['audit']==AUD and a['lane']=='B' and a['cpu']==4 and a['checker_sha']==s['checker.py'] and a['ownership_sha']==s['OWNERSHIP.json'] and a['review_sha']==s['SOURCE-REVIEW.md'] and a['prelock_sha']==H(p/'PRELOCK-GENERIC.sha256')
clk=('start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns');assert all(n[k]==a[k]==rr[k]==t['clock'][k]for k in clk)
for x in ('','_mono'):
 st=a['start'+x+'_ns'];hd=a['hard'+x+'_ns'];cs=a['combined_start'+x+'_ns'];ch=a['combined_hard'+x+'_ns'];assert hd-st==60*10**9 and ch-cs==600*10**9 and cs<st<hd<=ch
assert n['native_exit']==t['exit_code']==rr['exit_code']==actor['exit_code']==0 and all(v['status']=='PASS' and v['guard_stop']is None for v in (n,t,rr,actor)) and n['remaining_processes']==t['remaining_processes']==actor['remaining_processes']==[]
assert a['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=t['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=t['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert 0<n['wait4_HWM']<=n['aggregate_HWM']<128<<20 and 0<n['peak_AS']<=128<<20 and 0<n['peak_RSS']<128<<20 and 0<n['peak_scratch']<16<<20 and n['proc_samples']>0 and n['samples']>0 and 0<n['native_cpu_s']<=60
assert 0<t['wait4_HWM_bytes']+t['root_parent_HWM_bytes']<128<<20 and 0<t['peak_AS_bytes']<=128<<20 and 0<t['peak_RSS_bytes']<128<<20 and 0<t['peak_owned_bytes']<16<<20 and t['samples']>0
assert n['auth_sha']==rr['authorization_sha']==H(p/'AUTH-GENERIC.json') and n['prelock_sha']==rr['prelock_sha']==H(p/'PRELOCK-GENERIC.sha256') and n['stdout_sha']==H(p/'GENERIC.stdout') and n['stderr_sha']==H(p/'GENERIC.stderr') and (p/'GENERIC.stderr').read_bytes()==b'' and n['monitor_sha']==H(R/'GENERIC-MONITOR.jsonl')==H(p/'GENERIC-monitor.json')
assert rr['native_sha']==H(R/'GENERIC-NATIVE.json') and rr['result_sha']==H(p/'GENERIC.json') and actor['disposition_sha']==t['disposition_sha']==H(R/'GENERIC-DISPOSITION.json') and actor['controller_sha']==t['actor_sha'] and actor['release_sha']==t['release_sha']
g=J(p/'GENERIC.json');b=J(p/'GENERIC-PILOT.json');assert g['status']==b['status']=='PASS' and g['lane']==b['lane']=='B' and g['pilot_sha']==H(p/'GENERIC-PILOT.json') and g['pilot_bytes']==(p/'GENERIC-PILOT.json').stat().st_size
spec=J(p/'CONTROLS.json');assert g['controls']==[x['name']for x in spec] and len(spec)==len(b['control_evidence'])==52
for x,y in zip(spec,b['control_evidence']):
 assert y['name']==x['name'] and y['expected']==y['actual']==x['expected'] and y['status']=='PASS'
 count=2 if x['name']=='STATIC_ROLE_MUTATION' else 1
 assert len(y['subchecks'])==count and all(v==dict(expected=x['reason'],actual=x['reason'],status='PASS')for v in y['subchecks'])
times_=g['pilots'];Q=2*(10*max(x['proof_ns']for x in times_)+20*max(x['ingress_ns']for x in times_)+10*max(x['writer_ns']for x in times_))+10**10
elapsed=max(n['observed_exit_epoch_ns']-a['start_ns'],n['observed_exit_monotonic_ns']-a['start_mono_ns'])
assert Q==g['qualification_ns']==rr['qualification_ns']<120*10**9 and 0<g['elapsed_ns']<=elapsed==rr['elapsed_ns']<60*10**9
proj=sum((p/k).stat().st_size for k in set(s)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC-PILOT.json'})+10*max(x['bytes']for x in times_)+65536
assert g['projected_bytes']==proj<14<<20
for i,(z,timing) in enumerate(zip(b['records'],times_)):
 e='XY'[i];r=z['roster'];row=z['row'];x=z['main'].encode();c=z['ecp_main'].encode()
 assert x==z['pin'].encode()==(p/f'FIXTURE-{e}-SOURCE-main.json').read_bytes()==(p/f'FIXTURE-{e}-SOURCE-pin.json').read_bytes() and c==z['ecp_pin'].encode()==(p/'FIXTURE-ECP-main.dat').read_bytes()==(p/'FIXTURE-ECP-pin.dat').read_bytes()
 assert z['source_bytes']==z['coefficient_bytes']==len(x)==len(c)==20480 and git(x)==r['source_git'] and sha(x)==r['source_sha']
 starts=c.decode().split(e+' nelec 10\n',1)[1];sec=(e+' nelec 10\n'+starts.split('Y nelec',1)[0]).strip() if e=='X' else (e+' nelec 10\n'+starts).strip()
 assert sha(sec.encode())==r['section_sha']
 ch=None;coeff=[]
 for l in sec.splitlines()[1:]:
  f=l.split()
  if f[0]==e:ch=f[1].lower()
  else:coeff.append((ch,int(f[0]),F(f[1]),F(f[2])))
 assert len(coeff)==8 and r['N']==20-i
 assert len(canon(row))==timing['bytes'] and all(0<timing[k]<=g['elapsed_ns']for k in ('proof_ns','ingress_ns','writer_ns'))
 check_row(r,row,coeff)
arc=b['records'][0]['row']['proof']['archive_auth'];raw=(p/'HIST-LOWER-ARCHIVE.tar.gz').read_bytes();assert arc['archive_sha']==sha(raw) and arc['archive_bytes']==len(raw)
ro=J(p/'ROSTER.json');expected={}
with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz')as t:
 fs=[x for x in t.getmembers()if x.isfile()];assert len(fs)==arc['member_count'] and sum(x.size for x in fs)==arc['decompressed_bytes']
 old=t.extractfile('qmbl_ecp_remaining/pyscf/v2.11.0_ccECP.dat').read();assert sha(old)==arc['old_coefficient_sha']
 for z in ro:
  x=t.extractfile('qmbl_ecp_remaining/official/'+z['id']+'.json').read()
  expected[z['id']]={'source_sha':sha(x),'source_git':git(x),'bytes':len(x),'section_sha':z['section_sha']}
assert arc['rows']==expected
print('all52 controls, exact source/archived receipts, final56/native/outer/resource PASS', 'Q',Q,'elapsed',elapsed,'projection',proj,'final',H(p/'GENERIC-FINAL.sha256'),'native',H(R/'GENERIC-NATIVE.json'),'root',H(p/'GENERIC-root-receipt.json'),'outer',H(P/'B-GENERIC-DIRECT-NATIVE.json'))
