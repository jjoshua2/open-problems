# Independent read-only Atom10 A actual target audit. Does not import checker.
import json,hashlib,math,itertools,re,tarfile,io
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
P=Path('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-LaneA-actual-20270102')
R=Path('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-root-native-20270102/A')
D=Path('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-parent-direct-20270102')
h=lambda b:hashlib.sha256(b).hexdigest()
git=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
J=lambda p:json.loads(p.read_bytes())
canon=lambda x:(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n').encode()
S=1<<512
def ceil(x):return -((-x.numerator)//x.denominator)
def point(x):
 x=F(x)*S;return x.numerator//x.denominator,ceil(x)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[1],-x[0]
def mul(x,y):
 z=[F(i*j,S)for i in x for j in y];lo=min(z);return lo.numerator//lo.denominator,ceil(max(z))
def div(x,y):
 assert y[0]>0
 z=[F(i*S,j)for i in x for j in y];lo=min(z);return lo.numerator//lo.denominator,ceil(max(z))
def rt(x):
 assert x[0]>=0
 a=math.isqrt(x[0]*S);b=math.isqrt(x[1]*S);return a,b+(b*b<x[1]*S)
def total(xs):
 r=(0,0)
 for x in xs:r=add(r,x)
 return r
def enclosed(x,iv):
 assert F(iv[0])<=F(x[0],S)<=F(x[1],S)<=F(iv[1]),(x,iv)
def atan(n):
 t=sum((F((-1)**k,(2*k+1)*n**(2*k+1))for k in range(150)),F(0));r=t+F(1,301*n**301);return point(t)[0],point(r)[1]
PI=add(mul(point(16),atan(5)),neg(mul(point(4),atan(239))))
def hp(x,n):return mul(point(F(x)**(n//2)),rt(point(x))) if n%2 else point(F(x)**(n//2))
def poly(items):
 d={}
 for k,v in items:d[k]=d.get(k,F(0))+F(v)
 return {k:v for k,v in d.items()if v}
def product(a,b):return poly((tuple(i+j for i,j in zip(m,n)),c*d)for m,c in a.items()for n,d in b.items())
base=(F(1),)*4+(F(1,16),)+(F(1,4),)*5
def modes(l):
 a=[x*l for x in base];c=F(3,2)/(a[0]+a[4])
 p=[{(0,0,0):F(1)},{(1,0,0):F(1)},{(0,1,0):F(1)},{(0,0,1):F(1)},{(2,0,0):F(1),(0,2,0):F(1),(0,0,2):F(1),(0,0,0):-c},{(1,1,0):F(1)},{(1,0,1):F(1)},{(0,1,1):F(1)},{(2,0,0):F(1),(0,2,0):F(-1)},{(0,0,2):F(2),(2,0,0):F(-1),(0,2,0):F(-1)}]
 return a,p
def df(k):return math.prod(range(k,0,-2))
def moment(p,a):
 return sum((c*math.prod(F(df(k-1),1)/(2*a)**(k//2)for k in m)for m,c in p.items()if all(k%2==0 for k in m)),F(0))
def gram(a,p):return [[moment(product(x,y),a[i]+a[j])for j,y in enumerate(p)]for i,x in enumerate(p)]
def kinetic(p,a):
 terms=[]
 for m,c in p.items():
  terms.append((m,(-4*a*sum(m)-6*a)*c))
  for k in range(3):
   s=list(m);s[k]+=2;terms.append((tuple(s),4*a*a*c))
   if m[k]>=2:s=list(m);s[k]-=2;terms.append((tuple(s),m[k]*(m[k]-1)*c))
 return -moment(product(p,poly(terms)),2*a)/(2*moment(product(p,p),2*a))
def gamma(n):
 if n%2:
  p=(n-1)//2;return mul(point(F(df(2*p-1),2**p)),rt(PI))
 return point(math.factorial(n//2-1))
def radial_raw(p,a,q,b):
 terms=[]
 for m,c in product(p,p).items():
  if any(k%2 for k in m):continue
  ang=F(math.prod(df(k-1)for k in m),df(sum(m)+1))
  n=sum(m)+q+3
  terms.append(div(mul(point(c*ang/2),gamma(n)),hp(2*a+b,n)))
 return total(terms)
def radial(p,a,q,b):return div(radial_raw(p,a,q,b),radial_raw(p,a,0,F(0)))
# Independent Wick pair recurrence, polynomial in w=u^2.
def plus(a,b):
 c=[F(0)]*max(len(a),len(b))
 for i,x in enumerate(a):c[i]+=x
 for i,x in enumerate(b):c[i]+=x
 return tuple(c)
def pm(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return tuple(c)
def scale(a,c):return tuple(x*c for x in a)
@lru_cache(None)
def wick(m,n,A,B):
 if m+n==0:return (F(1),)
 if (m+n)%2:return (F(0),)
 if m:
  a=(F(0),)
  if m>=2:a=scale(pm((F(1,2)/A,-B/(2*A*(A+B))),wick(m-2,n,A,B)),m-1)
  if n:a=plus(a,scale(pm((F(0),F(1,2)/(A+B)),wick(m-1,n-1,A,B)),n))
  return a
 return scale(pm((F(1,2)/B,-A/(2*B*(A+B))),wick(0,n-2,A,B)),n-1)
def trim(v):
 v=list(v)
 while len(v)>1 and not v[-1]:v.pop()
 return v
def integral(p,q,A,B,norm):
 v=(F(0),)
 for m,c in p.items():
  for n,d in q.items():
   u=(F(1),)
   for k in range(3):u=pm(u,wick(m[k],n[k],A,B))
   v=plus(v,scale(u,c*d))
 val=sum((x/F(2*k+1)for k,x in enumerate(v)),F())
 pre=div(point(2),mul(mul(point(A*B),rt(PI)),rt(point(A+B))))
 return div(mul(point(val),pre),norm),trim(v)
def normred(p,a):return div(point(moment(product(p,p),2*a)),hp(2*a,3))
def coeffs(raw,e):
 s=raw.decode('ascii');ls=s.splitlines();ends=[i for i,x in enumerate(ls)if x.strip()=='END'];assert not ends or ends==[len(ls)-1]
 if ends:s='\n'.join(ls[:-1])+'\n'
 m=list(re.finditer(r'^([A-Za-z]{1,2}) nelec ([0-9]+)$',s,re.M));i=next(i for i,x in enumerate(m)if x[1]==e)
 sec=s[m[i].start():m[i+1].start() if i+1<len(m)else len(s)].strip();out=[]
 for l in sec.splitlines()[1:]:
  x=l.split()
  if x[0]==e:k=x[1].lower()
  else:out.append((k,int(x[0]),F(x[1]),F(x[2])))
 return sec,out
def audit(v):
 r=v['roster'];w=v['row'];q=w['proof'];N=r['N'];raw=v['ecp_main'].encode('ascii');sec,ch=coeffs(raw,r['element']);assert h(sec.encode())==r['section_sha']
 a,p=modes(F(1));g=gram(a,p)
 assert q['base_exponents']==list(map(str,a)) and q['base_polynomials']==[[[*m,str(c)]for m,c in sorted(x.items())]for x in p]
 assert [[F(x)for x in z]for z in q['gram']]==g and all(g[i][j]==0 for i in range(10)for j in range(10)if i!=j) and all(g[i][i]>0 for i in range(10))
 assert q['orbital_l']==[0,1,1,1,0,2,2,2,2,2]
 norm=[normred(x,y)for x,y in zip(p,a)]
 table={}
 for row,(i,j)in zip(q['eri_table'],((i,j)for i in range(10)for j in range(i,10))):
  assert (row['i'],row['j'])==(i,j)
  ij=product(p[i],p[j]);n=mul(norm[i],norm[j])
  x,px=integral(product(p[i],p[i]),product(p[j],p[j]),2*a[i],2*a[j],n)
  y,py=integral(ij,ij,a[i]+a[j],a[i]+a[j],n)
  assert px==trim(list(map(F,row['J_poly']))) and py==trim(list(map(F,row['K_poly'])))
  enclosed(x,row['J']);enclosed(y,row['K']);table[i,j]=(x,y)
 assert len(table)==len(q['eri_table'])==55
 occ=[[s,i]for s,n in [(0,r['N_up']),(1,r['N_dn'])]for i in range(n)];assert q['occupations']==occ
 cand=q['candidates'];assert len(cand)==4
 ticks=[]
 for ix,l in enumerate([F(1,2),F(1),F(2),F(4)]):
  z=cand[ix];assert z['index']==ix and F(z['lambda'])==l
  aa,pp=modes(l);gg=gram(aa,pp);assert list(map(F,z['gram_diag']))==[gg[i][i]for i in range(10)]
  orb=[]
  for i,(x,aa0,ob) in enumerate(zip(pp,aa,z['onebody'])):
   k=kinetic(x,aa0);assert F(ob['kinetic'])==k
   nuc=mul(point(-(r['Z']-r['core_electrons'])),radial(x,aa0,-1,F(0)));enclosed(nuc,ob['nuclear']);L=q['orbital_l'][i];assert ob['l']==L
   terms=[]
   for (channel,n,b,c),t in zip(ch,ob['terms']):
    choose=channel=='ul' or (channel=='s' and L==0)or(channel=='p' and L==1)
    assert (t['channel'],t['n'],F(t['beta']),F(t['c']),t['selected'])==(channel,n,b,c,choose)
    e=mul(point(c),radial(x,aa0,n-2,b)) if choose else (0,0);enclosed(e,t['value']);terms.append(e)
   assert len(terms)==len(ch)==len(ob['terms'])
   o=total([point(k),nuc]+terms);enclosed(o,ob['total']);orb.append(o)
  sp=[]
  for t,(i,j) in zip(z['spin_pairs'],itertools.combinations(range(N),2)):
   s,u=occ[i];b,vv=occ[j];x,y=table[tuple(sorted((u,vv)))];sc=rt(point(l))
   x=mul(x,sc);y=mul(y,sc) if s==b else (0,0)
   assert (t['a'],t['b'],t['i'],t['j'],t['same_spin'])==(i,j,u,vv,s==b)
   enclosed(x,t['J']);enclosed(y,t['K']);v0=add(x,neg(y));enclosed(v0,t['net']);sp.append(v0)
  assert len(sp)==len(z['spin_pairs'])==N*(N-1)//2
  e=total([orb[i]for _,i in occ]+sp);enclosed(e,z['interval']);lo,hi=map(F,z['interval']);assert hi-lo<=F(1,10**8)
  up=F(ceil(hi*10**10),10**10);assert up==F(z['upper']) and up>=F(r['active_lower']);ticks.append(up)
 j=min(range(4),key=lambda i:ticks[i]);assert j==q['selected_index'] and F(w['upper_total'])==F(w['upper_physical'])==ticks[j] and w['negative']==(ticks[j]<0)
 print('actual row',r['id'],N,'55 J/K polynomials; four full candidate ledgers rigorously enclosed',flush=True)
def metadata_target():
 rawman=(P/'TARGET-FINAL.sha256').read_bytes();man=dict(x.split('  ',1)[::-1]for x in rawman.decode().splitlines())
 assert len(man)==74 and set(f.name for f in P.iterdir())==set(man)|{'TARGET-FINAL.sha256'} and all(h((P/k).read_bytes())==v for k,v in man.items())
 pman=(P/'PRELOCK-TARGET.sha256').read_bytes();pre=dict(x.split('  ',1)[::-1]for x in pman.decode().splitlines());assert len(pre)==59 and all(h((P/k).read_bytes())==v for k,v in pre.items())
 gman=(P/'GENERIC-FINAL.sha256').read_bytes();gm=dict(x.split('  ',1)[::-1]for x in gman.decode().splitlines());assert len(gm)==56 and all(h((P/k).read_bytes())==v for k,v in gm.items())
 assert h(gman)=='0236429667aab431e74e074eea6133ac69f051688837a19a50e446ec5b660b4d' and h((P/'GENERIC-REVIEW.md').read_bytes())=='6525af2101812805ba056fb2c1124a16cd2e291445d2bcd5e67cb4a32c2656f1'
 g=J(P/'GENERIC.json');raw=J(P/'GENERIC-PILOT.json');ctr=J(P/'CONTROLS.json');assert len(ctr)==len(raw['control_evidence'])==52
 for x,y in zip(ctr,raw['control_evidence']):assert y==dict(name=x['name'],expected=x['expected'],actual=x['expected'],status='PASS',subchecks=[dict(expected=x['reason'],actual=x['reason'],status='PASS')])
 assert g['controls']==[x['name'] for x in ctr]
 a=J(P/'AUTH-TARGET.json');ga=J(P/'AUTH-GENERIC.json');ad=J(P/'TARGET-ADMISSION.json');n=J(R/'TARGET-NATIVE.json');r=J(R/'TARGET-root-receipt.json');actor=J(R/'TARGET-ACTOR-OBSERVED.json');par=J(D/'A-TARGET-DIRECT-NATIVE.json')
 assert n['status']==r['status']==actor['status']==par['status']=='PASS' and n['native_exit']==actor['exit_code']==par['exit_code']==0 and n['guard_stop']==par['guard_stop']==actor['guard_stop']==None and n['remaining_processes']==par['remaining_processes']==actor['remaining_processes']==[]
 assert a['claim_commit']==n['claim_commit']==r['claim_commit']==par['claim_commit']==actor['claim_commit']=='0195d9e0968dbfde756df16784270fe75b620b46'
 assert a['checker_sha']==h((P/'checker.py').read_bytes())=='68189523f6d4b9fb53c0e57020cd9113a542a23b56779ae044b31255da80662b'
 assert a['prelock_sha']==h(pman)==n['prelock_sha'] and n['auth_sha']==h((P/'AUTH-TARGET.json').read_bytes())==r['authorization_sha'] and a['target_admission_sha']==h((P/'TARGET-ADMISSION.json').read_bytes())
 assert ad['status']=='QUALIFIED-BOTH' and ad['lane']=='A' and ad['prior_target'] is None and ad['generics']['A']['final_sha']==h(gman) and ad['generics']['A']['review_sha']==h((P/'GENERIC-REVIEW.md').read_bytes())
 assert all(v['status']=='PASS' and 0<v['qualification_ns']<120*10**9 for v in ad['generics'].values())
 assert ad['generics']['A']['qualification_ns']==g['qualification_ns']==32402091740
 for k in ('start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns'):assert a[k]==n[k]==r[k]==par['clock'][k]==ad[k]
 for suf,obs in [('ns','observed_exit_epoch_ns'),('mono_ns','observed_exit_monotonic_ns')]:
  assert a['hard_'+suf]-a['start_'+suf]==120*10**9 and a['combined_hard_'+suf]-a['combined_start_'+suf]==600*10**9 and a['combined_start_'+suf]==ga['combined_start_'+suf]==ga['start_'+suf] and a['start_'+suf]<=n[obs]<=actor[obs]==par[obs]<a['hard_'+suf]
  assert ad['generics']['A'][obs]<ad['generics']['B']['start_'+suf]<=ad['generics']['B'][obs]<a['start_'+suf]
  assert a['combined_hard_'+suf]-a['start_'+suf]>=330*10**9 and a['combined_hard_'+suf]-a['start_'+suf]>sum(v['qualification_ns']for v in ad['generics'].values())+90*10**9
 assert 0<n['native_cpu_s']<=120 and 0<n['proc_samples']<=n['samples'] and par['samples']>0 and n['peak_AS']<=128*2**20 and n['peak_RSS']<128*2**20 and n['aggregate_HWM']<128*2**20 and par['peak_AS_bytes']<=128*2**20 and par['peak_RSS_bytes']<128*2**20 and par['peak_owned_bytes']<14*2**20 and n['peak_scratch']<14*2**20
 assert r['native_sha']==h((R/'TARGET-NATIVE.json').read_bytes()) and r['final_sha']==h(rawman) and r['result_sha']==h((P/'TARGET.json').read_bytes()) and n['monitor_sha']==h((R/'TARGET-MONITOR.jsonl').read_bytes())==r['monitor_sha'] and par['monitor_sha']==h((D/'A-TARGET-MONITOR.jsonl').read_bytes())
 assert par['disposition_sha']==actor['disposition_sha']==h((R/'TARGET-DISPOSITION.json').read_bytes())
 assert n['stdout_sha']==h((P/'TARGET.stdout').read_bytes()) and n['stderr_sha']==h((P/'TARGET.stderr').read_bytes()) and (P/'TARGET.stderr').read_bytes()==b''
 for f in (R/'TARGET-MONITOR.jsonl',D/'A-TARGET-MONITOR.jsonl'):
  z=[json.loads(x)for x in f.read_text().splitlines()]
  if 'processes' in z[0]:
   assert len(z)==n['samples'] and all(q['AS']==sum(v[3]for v in q['processes']) and q['RSS']==sum(v[4]for v in q['processes']) for q in z) and max(q['AS']for q in z)==n['peak_AS'] and max(q['RSS']for q in z)==n['peak_RSS'] and max(q['owned_bytes']for q in z)==n['peak_scratch']
  else:
   assert len(z)==par['samples'] and all(q['as_bytes']==sum(v[2]for v in q['tree'])and q['rss_bytes']==sum(v[3]for v in q['tree'])for q in z) and max(q['as_bytes']for q in z)==par['peak_AS_bytes'] and max(q['rss_bytes']for q in z)==par['peak_RSS_bytes'] and max(q['owned_bytes']for q in z)==par['peak_owned_bytes']
 u=J(P/'TARGET.json');assert u['status']=='PASS' and u['qualified_count']==10 and len(u['rows'])==10 and len(canon(u))<=65536
 roster=J(P/'ROSTER.json');ec=(P/'ECP-v213.dat').read_bytes();assert ec==(P/'ECP-v215.dat').read_bytes() and h(ec)=='39cec6e4c1daaf74f58a81c01292ea6922e67d9fb7f94e409bd822a63f50adca'
 old=(P/'HIST-LOWER-ARCHIVE.tar.gz').read_bytes();assert h(old)=='4335d20049ec703397b8d70eb331ac5f9934516cf805ec82e75d08164b3d2ba8'
 recs=[];ceiling=max(v['bytes']for v in g['pilots'])
 import csv
 low={x['instance']:x for x in csv.DictReader(io.StringIO((P/'CURRENT-LOWER.csv').read_text()))};upp={l.split('|')[1].strip().strip(chr(96)).split()[0].strip(chr(96))for l in (P/'CURRENT-UPPER.md').read_text().splitlines() if l.startswith('|') and l.split('|')[1].strip()}
 with tarfile.open(fileobj=io.BytesIO(old),mode='r:gz')as t:
  oldec=t.extractfile('qmbl_ecp_remaining/pyscf/v2.11.0_ccECP.dat').read()
  for i,(v,row) in enumerate(zip(roster,u['rows'])):
   a0=(P/f'SOURCE-{i}-main.json').read_bytes();a1=(P/f'SOURCE-{i}-pin.json').read_bytes();ar=t.extractfile('qmbl_ecp_remaining/official/'+v['id']+'.json').read()
   assert a0==a1==ar and git(a0)==v['source_git'] and h(a0)==v['source_sha'] and len(a0)==v['source_bytes']
   d=J(P/f'SOURCE-{i}-main.json');params=d['params'];assert d['model']=='Atom' and d['lattice']=='atom' and d['boundary']=='O' and d['n_sites']==1 and d['instance_id']==v['id'] and d['n_electrons']==v['N'] and params['basis']=='none' and params['charge']==0 and params['element']==v['element'] and params['core_electrons']==v['core_electrons']==10 and params['Z']==v['Z'] and params['N_up']==v['N_up'] and params['N_dn']==v['N_dn'] and params['variant']==v['variant']
   sec,terms=coeffs(ec,v['element']);sec0,terms0=coeffs(oldec,v['element']);assert sec==sec0 and terms==terms0 and h(sec.encode())==v['section_sha'] and len(terms)==8
   lr=low[v['id']];assert v['id']not in upp and F(lr['storage_per_physical_factor'])==v['storage_factor']==1 and F(lr['physical_lower_exact'])==F(lr['storage_total_lower_exact'])==F(v['active_lower'])==F(v['raw_lower'])
   b=(P/f'ROW-{i}.json').read_bytes();w=json.loads(b);assert canon(w)==b and row['row_sha']==h(b) and row['bytes']==len(b)<=ceiling and all(row[k]==w[k]for k in ('id','upper_total','upper_physical','negative','status'))
   assert all(w[k]==v[k]for k in ('id','N','N_up','N_dn','Z','element','source_git','source_sha','section_sha','active_lower','raw_lower')) and w['core']==v['core_electrons'] and w['lower_sanity'] and w['material']
   recs.append({'roster':v,'row':w,'ecp_main':ec.decode('ascii')})
 assert u['negative_count']==sum(v['row']['negative']for v in recs) and sum(x['bytes']for x in u['rows'])+len(canon(u))<=10*ceiling+65536
 print('actual target metadata PASS',len(man),'rows',len(recs),'negative',u['negative_count'],'GFINAL',h(gman),'TFINAL',h(rawman),'native',h((R/'TARGET-NATIVE.json').read_bytes()),'parent',h((D/'A-TARGET-DIRECT-NATIVE.json').read_bytes()),flush=True)
 return recs
for rec in metadata_target():audit(rec)
print('INDEPENDENT A TARGET PASS exact rational Wick and 512-bit directed readback')
