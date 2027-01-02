import json,hashlib,math,itertools,stat
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal,localcontext
T=Path('/tmp');stem='Hchain25-packed-Wick-generic-engineering-LaneS';D=T/(stem+'-actual-20270102');R=T/(stem+'-native-20270102');Z=T/(stem+'-terminal-seal-20270102');C=T/(stem+'-native-config.json')
sha=lambda b:hashlib.sha256(b).hexdigest()
def read(p):return p.read_bytes()
def canonical(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=True,allow_nan=False)+'\n').encode()
def obj(p):
 b=read(p);x=json.loads(b);assert b==canonical(x);return x
def seal(p,d):
 q={}
 for l in read(p).decode().splitlines():
  if len(l)>66 and l[64:66]=='  ' and all(c in '0123456789abcdef' for c in l[:64]):q[l[66:]]=l[:64]
 assert set(q)=={p.name for p in d.iterdir()} and all(sha(read(d/k))==v for k,v in q.items());return q
s=seal(Z/'STAGE-SHA256.txt',D);n=seal(Z/'NATIVE-SHA256.txt',R);assert len(s)==17 and len(n)==4 and 'GENERIC.json' not in s and 'ENGINEERING-ROW.tmp' not in s
assert s['GENERIC-PILOT.json']=='11edc67587fe535560d856fee46a89f799b853ad1bcf2493b381f74cd041cc6d' and n['NATIVE.json']=='81d148820e4ecfdd387139c41e139ef2a2608cb3c8c81319cba759e0dc4a783e'
a=obj(D/'AUTH.json');c=obj(C);v=obj(R/'NATIVE.json');x=obj(D/'GENERIC-PILOT.json');assert v['config_sha']==sha(read(C)) and v['monitor_sha']==n['monitor.jsonl'] and v['auth_sha']==s['AUTH.json'] and v['prelock_sha']==s['PRELOCK.sha256']
assert v['status']=='NONWIN' and v['engineering_status'] is None and v['native_exit']==-9 and v['guard_stop']=="RuntimeError('aggregate sampled AS/RSS')" and v['remaining_processes']==v['residue_observed']==[] and v['cleanup_kills']==1
cap=128<<20;assert v['aggregate_hwm_bound_bytes']==v['parent_hwm_bytes']+v['wait4_hwm_bytes']<cap and 0<v['native_cpu_s']<60
assert v['original_hard_ns']-v['original_start_ns']==v['original_hard_mono_ns']-v['original_start_mono_ns']==60*10**9
for k in ['start_ns','start_mono_ns','hard_ns','hard_mono_ns']:assert a[k]==c[k]==v['original_'+k]
assert v['command']==c['command'] and v['release_sha']==c['release_sha']
assert all(sha(read(Path(k)))==h for k,h in c['support_hashes'].items())
pre={l[66:]:l[:64] for l in read(D/'PRELOCK.sha256').decode().splitlines()};assert len(pre)==14 and all(s[k]==h for k,h in pre.items())
mon=[json.loads(l) for l in read(R/'monitor.jsonl').splitlines()];assert len(mon)==v['samples']==v['limit_samples']==1823
for row in mon:
 assert len(row['tree'])==2 and row['as_bytes']==sum(z[2] for z in row['tree'])<=cap and row['rss_bytes']==sum(z[3] for z in row['tree'])<cap and min(z[2] for z in row['tree'])>0 and min(z[3] for z in row['tree'])>0
 assert row['direct_birth']==v['direct_birth'] and row['exec_identity']==v['exec_identity'] and all(z['affinity']==[5] and z['limits']==[[cap,cap],[60,60],[16<<20,16<<20],[0,0]] for z in row['limits_by_pid'].values())
 assert row['owned_bytes']<14<<20 and a['start_ns']<=row['epoch_ns']<v['finish_epoch_ns'] and a['start_mono_ns']<=row['mono_ns']<v['finish_mono_ns']
assert max(z['as_bytes'] for z in mon)<=v['peak_observed_AS_bytes'] and max(z['rss_bytes'] for z in mon)<=v['peak_observed_RSS_bytes']
assert all(y['mono_ns']>z['mono_ns'] for z,y in zip(mon,mon[1:]))
assert x['status']=='PASS' and x['phase']=='generic' and x['lane']=='S' and x['audit']==a['audit'] and x['claim_commit']==a['claim_commit']
names='FIXTURE_SCOPE SOURCE_TWIN SOURCE_DIGEST SPIN_SUPPORT GRAM_INVERSE DYADIC_CAP QUANTIZE DELTA_BOUND COUNT CROSS_SPIN REVERSE DIGIT_WIDTH NEGATIVE_CARRY FINAL_RESIDUE SYMMETRY DIRECT_EQUALITY WRITER_CAP AUTHORITY'.split()
assert [r['name'] for r in x['controls']]==names and sum(len(r['subchecks']) for r in x['controls'])==50
assert all(r['status']=='PASS' and all(t['status']=='PASS' and t['actual']==t['expected'] for t in r['subchecks']) for r in x['controls'])
def iv(z):return tuple(F(int(a,16),int(b,16)) for a,b in z)
def matrix(z):return [[iv(v) for v in r] for r in z]
def mul(a,b):
 v=[x*y for x in a for y in b];return min(v),max(v)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mid(a):return sum(a)/2
def norm(x):return max(abs(x[0]),abs(x[1]))
Q=1<<192;G=1<<256
def corr(P,S,sites,z):
 N=z['N'];H=2*N-2;groups=[];K=0;delta=F(0);h=hashlib.sha256()
 for spin,a in enumerate(sites):
  g=[]
  for i,j in itertools.product(range(len(a)),repeat=2):
   p=[]
   for k in range(len(a)):
    m=a[k]+a[j];u=mul(P[spin][i][k],S[spin][k][j]);q=math.floor(Q*mid(u));K=max(K,abs(q));delta=max(delta,norm((u[0]-F(q,Q),u[1]-F(q,Q))));p.append((m,q));h.update(f'{spin},{i},{j},{m},{q}\n'.encode())
   g.append(p)
  groups.append(g)
 out=[0]*(2*H+1);count=out.copy()
 for a,g in zip(sites,groups):
  n=len(a)
  for i,j in itertools.product(range(n),repeat=2):
   for m,k in g[i*n+j]:
    for o,l in g[j*n+i]:out[m-o+H]+=k*l;count[m-o+H]+=1
 assert out==list(map(lambda v:int(v,16),z['coefficients'])) and count==z['counts'] and count==count[::-1] and out==out[::-1] and sum(count)==sum(len(a)**4 for a in sites)
 total=sum(count);w=max(2,(2*total*K*K).bit_length()+1);assert int(z['K'],16)==K and iv(z['delta'])==(delta,delta) and z['coefficient_sha']==h.hexdigest() and z['w']==w and w<=512
 E=2*F(K,Q)*delta+delta*delta;assert iv(z['error_unit'])==(E,E) and [iv(t) for t in z['interval_basis']]==[(F(1,Q*Q),)*2,(E,E)] and z['intervals']==[[[hex(v),-c],[hex(v),c]] for v,c in zip(out,count)]
 signed=sum(v<<(w*i) for i,v in enumerate(out));assert z['reencode_sha']==sha((hex(signed)+'\n').encode())
 return [(F(v,Q*Q)-c*E,F(v,Q*Q)+c*E) for v,c in zip(out,count)]
m=json.loads(read(D/'FIXTURE-METADATA.json'));assert s['FIXTURE-METADATA.json']=='50446a8fe19045d61144da832622c14365c7d4d7531323b3169ba90927527c39'
for fixture,z in zip(m['small'],x['tiny']):
 sites=fixture['sites'];H=2*fixture['N']-2;P=[matrix(t) for t in z['P']];S=[matrix(t) for t in z['S']]
 h=F(1,2**220)
 for mats,key in [(P,'P'),(S,'S')]:
  for a,b in zip(mats,fixture[key]):
   assert all(u==(F(v)-h,F(v)+h) for row,orig in zip(a,b) for u,v in zip(row,orig))
 B=corr(P,S,sites,z['correlation']);I=[(F(0),F(0))]*(2*H+1);C0=[F(0)]*len(I)
 for spin,s in enumerate(sites):
  for i,j,k,l in itertools.product(range(len(s)),repeat=4):
   d=s[j]+s[k]-s[l]-s[i]+H
   u=(F(1),F(1));v=F(1)
   for f in (P[spin][i][j],P[spin][k][l],S[spin][j][k],S[spin][l][i]):u=mul(u,f);v*=mid(f)
   I[d]=add(I[d],u);C0[d]+=v
 assert [iv(v) for v in z['direct_interval']]==I and [iv(v) for v in z['central']]==[(v,v) for v in C0]
 assert all(a<=b<=c<=d for (a,d),(b,c) in zip(B,I));print(z['id'],'exact tiny interval and direct correlation PASS')
times={'A':0,'B':0}
for k,z in enumerate(x['full']):
 f=obj(D/f'SYNTH-{k}-main.json');assert read(D/f'SYNTH-{k}-main.json')==read(D/f'SYNTH-{k}-pin.json') and f['id']==z['id']
 sites=f['sites'];P=[];S=[];alpha=F(f['alpha']);R=F(f['R'])
 for site,g in zip(sites,z['gram']):
  s=matrix(g['S']);p=matrix(g['P']);b=matrix(g['B']);s0=matrix(g['S0']);res=matrix(g['residual']);P.append(p);S.append(s)
  for i,j in itertools.product(range(25),repeat=2):
   x0=-alpha*R*R*(site[i]-site[j])**2/2
   with localcontext() as ctx:
    ctx.prec=110;u=Decimal(x0.numerator)/Decimal(x0.denominator);assert F(u)==x0
    v=u.exp();err=F(10)**(v.adjusted()-109)
   assert s[i][j][0]<=F(v)-err and F(v)+err<=s[i][j][1] if i!=j else s[i][j]==(F(1),F(1))
   assert s0[i][j]==(F(math.ceil(G*mid(s[i][j])-F(1,2)),G),)*2
   assert b[i][j][0]==b[i][j][1] and (G*b[i][j][0]).denominator==1
   t=(F(i==j),)*2
   for l in range(25):t=add(t,mul((-b[i][l][0],)*2,s[l][j]))
   assert res[i][j]==t
  r=max(sum(norm(t) for t in row) for row in res);bn=max(sum(abs(t[0]) for t in row) for row in b);e=r*bn/(1-r)
  assert 0<=r<F(1,2) and iv(g['r'])==(r,r) and iv(g['Bnorm'])==(bn,bn) and iv(g['radius'])==(e,e)
  for i,j in itertools.product(range(25),repeat=2):assert p[i][j]==(F(math.floor(G*(b[i][j][0]-e)),G),F(math.ceil(G*(b[i][j][0]+e)),G))
 corr(P,S,sites,z['correlation']);raw=canonical(z['correlation']);rr=z['runs'];assert ''.join(r['arm'] for r in rr)=='ABBABAAB' and all(r['sha256']==sha(raw) and r['bytes']==len(raw) and min(r['component_ns'],r['serialization_ns'],r['writer_ns'])>0 for r in rr)
 for a in 'AB':
  t=sum(r['component_ns'] for r in rr if r['arm']==a);times[a]+=t;assert t==z['component_ns'][a] and z['arm_total_ns'][a]==z['ingress_ns']+z['setup_ns']+sum(r['component_ns']+r['serialization_ns']+r['writer_ns'] for r in rr if r['arm']==a)
 print(z['id'],'exact residual/inverse enclosure & direct integer correlation all 781250 PASS',z['component_ns'])
print('TERMINAL NONWIN; incomplete speed diagnostic',times,'B/A',float(F(times['B'],times['A'])), 'actual native guard',"RuntimeError('aggregate sampled AS/RSS')")
