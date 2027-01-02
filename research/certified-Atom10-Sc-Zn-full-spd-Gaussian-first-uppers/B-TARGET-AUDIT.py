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

p=Path('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-LaneB-actual-20270102');R=Path('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-root-native-20270102/B');P=Path('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-parent-direct-20270102')
C='0195d9e0968dbfde756df16784270fe75b620b46';AUD='f5d1f0fe54711e41fa1562c5ca56c4679eaa0be704fd90f3495577d156105090'
def J(n):return json.loads(n.read_bytes())
def H(n):return sha(n.read_bytes())
def manifest(n,count):
 b=n.read_bytes();d={}
 for l in b.decode().splitlines():
  h,k=l.split('  ',1);assert re.fullmatch('[0-9a-f]{64}',h) and '/'not in k and k not in d;d[k]=h
 assert len(d)==count and b==''.join(d[k]+'  '+k+'\n'for k in sorted(d)).encode()
 for k,h in d.items():assert H(p/k)==h
 return d
m=manifest(p/'TARGET-FINAL.sha256',74);s=manifest(p/'PRELOCK-TARGET.sha256',59);g=manifest(p/'GENERIC-FINAL.sha256',56);st=manifest(p/'PRELOCK-GENERIC.sha256',48)
assert set(s)==set(g)|{'GENERIC-FINAL.sha256','GENERIC-REVIEW.md','TARGET-ADMISSION.json'}
assert set(m)==set(s)|{'PRELOCK-TARGET.sha256','AUTH-TARGET.json','TARGET.stdout','TARGET.stderr','TARGET.json'}|{f'ROW-{i}.json'for i in range(10)}
assert set(x.name for x in p.iterdir())==set(m)|{'TARGET-FINAL.sha256'}
assert H(p/'GENERIC-REVIEW.md')=='8d5ea326685e1d3e22da1823103dedbdb5a5f5fd6617fb44600d131edd973dc2' and H(p/'GENERIC-FINAL.sha256')=='383399a97afa79eb6e2c823130fffbe2b3451ff02d30da77ab30fa5b99c0e190'
common={k:v for k,v in st.items()if k not in ('checker.py','SOURCE-REVIEW.md','OWNERSHIP.json')};assert len(common)==45 and sha(''.join(common[k]+'  '+k+'\n'for k in sorted(common)).encode())=='4b198e2c3f64c9944b3095fd4d638989e6a9e4892892f743370a264f7953cc7a'
a=J(p/'AUTH-TARGET.json');n=J(R/'TARGET-NATIVE.json');rr=J(R/'TARGET-root-receipt.json');t=J(P/'B-TARGET-DIRECT-NATIVE.json');actor=J(R/'TARGET-ACTOR-OBSERVED.json');ad=J(p/'TARGET-ADMISSION.json');ga=J(p/'AUTH-GENERIC.json');gr=J(p/'GENERIC-root-receipt.json')
assert a['claim_commit']==C and a['audit']==AUD and a['lane']=='B' and a['cpu']==4 and a['status']=='AUTHORIZED-TARGET-ONCE' and a['checker_sha']==st['checker.py'] and a['ownership_sha']==st['OWNERSHIP.json'] and a['review_sha']==st['SOURCE-REVIEW.md'] and a['prelock_sha']==H(p/'PRELOCK-TARGET.sha256') and a['generic_review_sha']==H(p/'GENERIC-REVIEW.md') and a['generic_final_sha']==H(p/'GENERIC-FINAL.sha256') and a['target_admission_sha']==H(p/'TARGET-ADMISSION.json')
clk=('start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns');assert all(n[k]==a[k]==rr[k]==t['clock'][k]==ad[k]for k in clk)
assert ad['status']=='QUALIFIED-BOTH' and ad['lane']=='B' and ad['prior_target']['status']=='PASS'
ab=ad['generics']['B'];assert ab['status']=='PASS' and ab['final_sha']==H(p/'GENERIC-FINAL.sha256') and ab['review_sha']==H(p/'GENERIC-REVIEW.md') and ab['root_receipt_sha']==H(p/'GENERIC-root-receipt.json') and ab['native_sha']==H(R/'GENERIC-NATIVE.json') and ab['qualification_ns']==gr['qualification_ns']==14034423680
assert all(ab[k]==gr[k]==ga[k]for k in clk[:4]);assert all(ab[k]==gr[k]for k in ('observed_exit_epoch_ns','observed_exit_monotonic_ns','elapsed_ns'))
aa=ad['generics']['A'];assert aa['status']=='PASS' and all(re.fullmatch('[0-9a-f]{64}',aa[k])for k in ('final_sha','review_sha','native_sha','root_receipt_sha')) and all(re.fullmatch('[0-9a-f]{64}',ad['prior_target'][k])for k in ('disposition_sha','final_sha','native_sha','review_sha'))
for x in ('','_mono'):
 stt=a['start'+x+'_ns'];hd=a['hard'+x+'_ns'];cs=a['combined_start'+x+'_ns'];ch=a['combined_hard'+x+'_ns']
 assert hd-stt==120*10**9 and ch-cs==600*10**9 and cs<stt<hd<=ch and ga['combined_start'+x+'_ns']==cs and ga['combined_hard'+x+'_ns']==ch
 assert cs==aa['start'+x+'_ns'] and aa['hard'+x+'_ns']-aa['start'+x+'_ns']==60*10**9 and ab['hard'+x+'_ns']-ab['start'+x+'_ns']==60*10**9
 assert aa['start'+x+'_ns']<=aa['observed_exit_'+('monotonic' if x else 'epoch')+'_ns']<aa['hard'+x+'_ns'] and aa['observed_exit_'+('monotonic' if x else 'epoch')+'_ns']<=ab['start'+x+'_ns'] and ab['start'+x+'_ns']<=ab['observed_exit_'+('monotonic' if x else 'epoch')+'_ns']<ab['hard'+x+'_ns'] and ab['observed_exit_'+('monotonic' if x else 'epoch')+'_ns']<=stt
 assert ch-stt>=210*10**9 and ch-stt>ab['qualification_ns']+90*10**9
assert n['native_exit']==t['exit_code']==actor['exit_code']==0 and all(v['status']=='PASS' and v['guard_stop']is None for v in (n,t,actor)) and rr['status']=='PASS' and n['remaining_processes']==t['remaining_processes']==actor['remaining_processes']==[]
assert a['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=t['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=t['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert 0<n['wait4_HWM']<=n['aggregate_HWM']<128<<20 and 0<n['peak_AS']<=128<<20 and 0<n['peak_RSS']<128<<20 and 0<n['peak_scratch']<16<<20 and n['proc_samples']>0 and n['samples']>0 and 0<n['native_cpu_s']<=120
assert 0<t['wait4_HWM_bytes']+t['root_parent_HWM_bytes']<128<<20 and 0<t['peak_AS_bytes']<=128<<20 and 0<t['peak_RSS_bytes']<128<<20 and 0<t['peak_owned_bytes']<16<<20 and t['samples']>0
assert n['auth_sha']==rr['authorization_sha']==H(p/'AUTH-TARGET.json') and n['prelock_sha']==H(p/'PRELOCK-TARGET.sha256') and n['stdout_sha']==H(p/'TARGET.stdout') and n['stderr_sha']==H(p/'TARGET.stderr') and (p/'TARGET.stderr').read_bytes()==b'' and n['monitor_sha']==H(R/'TARGET-MONITOR.jsonl')==rr['monitor_sha']
assert rr['native_sha']==H(R/'TARGET-NATIVE.json') and rr['result_sha']==H(p/'TARGET.json') and rr['final_sha']==H(p/'TARGET-FINAL.sha256') and actor['disposition_sha']==t['disposition_sha']==H(R/'TARGET-DISPOSITION.json') and actor['controller_sha']==t['actor_sha'] and actor['release_sha']==t['release_sha']
assert git((p/'CURRENT-LOWER.csv').read_bytes())=='e62e795968c0c28c730a4c78d1324512d4bb8c86' and git((p/'CURRENT-UPPER.md').read_bytes())=='7f18e38d958882f46764d217b13d4c7b0a709cce'
rl={x['instance']:x for x in csv.DictReader(io.StringIO((p/'CURRENT-LOWER.csv').read_text()))};U=(p/'CURRENT-UPPER.md').read_text()
r=J(p/'TARGET.json');ro=J(p/'ROSTER.json');assert r['status']=='PASS' and r['phase']=='target' and r['lane']=='B' and r['claim_commit']==C and r['audit']==AUD and r['qualified_count']==len(r['rows'])==len(ro)==10
graw=J(p/'GENERIC-PILOT.json');arc=graw['records'][0]['row']['proof']['archive_auth'];raw=(p/'HIST-LOWER-ARCHIVE.tar.gz').read_bytes();assert arc['archive_sha']==sha(raw)
cp=(p/'ECP-v213.dat').read_bytes();assert cp==(p/'ECP-v215.dat').read_bytes() and git(cp)=='4a6fa235b59719ba8941bdfff648ea8ef22f8195'
def sec(b,e):
 s=b.decode();ls=s.splitlines();end=[i for i,z in enumerate(ls)if z.strip()=='END'];assert not end or end==[len(ls)-1]
 if end:s='\n'.join(ls[:-1])+'\n'
 ms=list(re.finditer(r'^([A-Za-z]{1,2}) nelec ([0-9]+)$',s,re.M));i=next(i for i,x in enumerate(ms)if x[1]==e);return s[ms[i].start():ms[i+1].start()if i+1<len(ms)else len(s)].strip()
pilotcap=max(x['bytes']for x in J(p/'GENERIC.json')['pilots'])
with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz')as tar:
 old=tar.extractfile('qmbl_ecp_remaining/pyscf/v2.11.0_ccECP.dat').read();assert sha(old)==arc['old_coefficient_sha']
 for i,z in enumerate(ro):
  b=(p/f'SOURCE-{i}-main.json').read_bytes();assert b==(p/f'SOURCE-{i}-pin.json').read_bytes()==tar.extractfile('qmbl_ecp_remaining/official/'+z['id']+'.json').read() and len(b)==z['source_bytes'] and sha(b)==z['source_sha'] and git(b)==z['source_git']
  src=json.loads(b);assert src['model']=='Atom' and src['lattice']=='atom' and src['boundary']=='O' and src['n_electrons']==z['N'] and src['n_sites']==1 and src['instance_id']==z['id']
  assert all(src['params'][k]==z[k]for k in ('element','Z','charge','N_up','N_dn','basis','variant','core_electrons'))
  assert z['id'] not in U and F(rl[z['id']]['physical_lower_exact'])==F(z['active_lower'])==F(z['raw_lower'])==F(rl[z['id']]['storage_total_lower_exact']) and F(rl[z['id']]['storage_per_physical_factor'])==z['storage_factor']==1
  ss=sec(cp,z['element']);assert ss==sec(old,z['element']) and sha(ss.encode())==z['section_sha'] and arc['rows'][z['id']]==dict(source_sha=z['source_sha'],source_git=z['source_git'],bytes=z['source_bytes'],section_sha=z['section_sha'])
  ch=None;coef=[]
  for line in ss.splitlines()[1:]:
   f=line.split()
   if f[0]==z['element']:ch=f[1].lower()
   else:coef.append((ch,int(f[0]),F(f[1]),F(f[2])))
  assert len(coef)==8 and [x[0]for x in coef]==['ul']*4+['s']*2+['p']*2
  rp=p/f'ROW-{i}.json';v=J(rp);m0=r['rows'][i]
  assert len(rp.read_bytes())==m0['bytes']<=pilotcap and H(rp)==m0['row_sha'] and rp.read_bytes()==canon(v) and all(v[k]==m0[k]for k in ('id','status','upper_physical','upper_total','negative'))
  assert all(v[k]==z[k]for k in ('id','N','N_up','N_dn','Z','element','source_sha','source_git','section_sha','active_lower','raw_lower')) and v['core']==10 and v['lower_sanity']is True and v['material']is True and all(F(c['upper'])>=F(z['active_lower'])for c in v['proof']['candidates'])
  check_row(z,v,coef)
assert r['negative_count']==sum(x['negative']for x in r['rows'])
print('all ten exact target rows and 40 candidates valid; sign count',r['negative_count'],'final',H(p/'TARGET-FINAL.sha256'),'native',H(R/'TARGET-NATIVE.json'),'root',H(R/'TARGET-root-receipt.json'),'actor',H(R/'TARGET-ACTOR-OBSERVED.json'),'outer',H(P/'B-TARGET-DIRECT-NATIVE.json'))
