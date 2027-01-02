import hashlib,json,pathlib,csv,math
from fractions import Fraction as F
P=pathlib.Path;root=P('/tmp');base='HEG3D-four-production-recovery'
S=[root/f'{base}-Lane{l}-actual-20270102' for l in 'AB'];R=[root/f'{base}-root-native-20270102/{l}' for l in 'AB']
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
J=lambda p:json.loads(p.read_bytes())
G=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def manifest(p):
 d={}
 for z in p.read_text().splitlines():
  v,k=z.split('  ');assert k not in d;d[k]=v
 return d
x=root/'HEG4-production-crosscomparison.json';assert H(x)=='db94b439780f3da874a88ce483ff1e147a921e0e8d2844dc4790ee091ecefc20';c=J(x);assert c['status']=='PASS'
assert H(root/'HEG4-production-crosscomparison.py')=='2bff18f56d702ea2011f1ec773ca3b208b3e0d463945fd65d06f2fa07497e8fc'
up=root/'Shastry64-poly-final-registry.md';low=root/f'{base}-common-source-20270102/CURRENT-LOWER.csv'
assert H(up)==c['upper_prior_sha256']=='43498ec02b5ad91c02436917c0affc008f8e9ec675d4bf0ba4b98cf970e149c4' and H(low)==c['lower_csv_sha256']=='5acffc68cacad2473d279604d0adf77eb469b8caa732a7dcb2414e1d0866ac61'
lr=list(csv.DictReader(low.open()));L={x['instance']:x for x in lr};assert len(lr)==len(L)
U={line.split('|')[1].strip().strip(chr(96)).split()[0] for line in up.read_text().splitlines() if line.startswith('|') and line.split('|')[1].strip()}
for i,(s,r) in enumerate(zip(S,R)):
 f=manifest(s/'TARGET-FINAL.sha256');p=manifest(s/'PRELOCK-TARGET.sha256');assert len(f)==72 and len(p)==63 and all(H(s/k)==v for k,v in f.items()) and all(f[k]==v for k,v in p.items())
 assert H(s/'CURRENT-LOWER.csv')==H(low)
 n=J(r/'TARGET-NATIVE.json');g=J(r/'TARGET-ACTOR-OBSERVED.json');a=J(r/'TARGET-root-receipt.json');d=J(r/'TARGET-DISPOSITION.json')
 assert d['final_sha']==a['final_sha']==H(s/'TARGET-FINAL.sha256') and d['native_sha']==a['native_sha']==H(r/'TARGET-NATIVE.json') and g['disposition_sha']==H(r/'TARGET-DISPOSITION.json') and n['native_exit']==g['exit_code']==0 and n['guard_stop'] is g['guard_stop'] is None and n['status']==g['status']==a['status']==d['status']=='PASS'
 assert a['result_sha']==H(s/'TARGET.json')
 if i==0:
  q=J(r/'TARGET-REVIEW-PIN.json');assert q['sha']==H(r/'TARGET-REVIEW.md')=='a4110ad67ce3ecf3d4255f351d6cf17674d5e9078b3f82d3bd3d0378476690cf' and q['status']=='PASS' and q['native_sha']==d['native_sha'] and q['final_sha']==d['final_sha'] and q['actor_sha']==H(r/'TARGET-ACTOR-OBSERVED.json')
 else:
  assert d['native_sha']=='470511860665d18801e010397753e210ae48d350c34bf90762d8a0dda410fa00' and d['final_sha']=='5b37bedfbc175a90c07932e54397fab39dff9869a6b7c17d1a0b00e5bf46d47c'
 print('LANE','AB'[i],d['final_sha'],d['native_sha'])
def I(x):return tuple(map(F,x))
def ov(a,b):a,b=I(a),I(b);assert a[0]<=a[1] and b[0]<=b[1] and max(a[0],b[0])<=min(a[1],b[1]);return max(a[1],b[1])-min(a[0],b[0])
ro=J(S[0]/'ROSTER.json');assert ro==J(S[1]/'ROSTER.json') and len(ro)==len(c['rows'])==4
count=0;maxh=F(0)
for i,rec in enumerate(c['rows']):
 a,b=[J(s/f'ROW-{i}.json') for s in S]; p,q=a['proof'],b['proof'];N=ro[i]['N'];key=ro[i]['id'];assert rec['id']==key==a['id']==b['id'] and key not in U
 for k in set(a)-{'proof'}: assert a[k]==b[k],k
 for k in ['M','H','pair_count','pair_histogram','occupations','primitive','reciprocal','real_histogram','reciprocal_histogram','volume0','tail']:assert p[k]==q[k],k
 for k in ('real_shells','reciprocal_shells'):
  assert len(p[k])==len(q[k]) and len(p[k])>0
  for v,w in zip(p[k],q[k]):
   assert v[:3]==w[:3]
   ov(v[3] if v[3] is not None else p['large_scalar_interval'],w[3] if w[3] is not None else q['large_scalar_interval'])
 for k in ('side_interval','kinetic_interval','exchange_interval','hartree_interval','self_interval','xi_interval','direct_interval','dilation_interval','U_total_interval','U_physical_interval'):ov(p[k],q[k])
 ov(p['pi_interval'],q['pi']);ov(p['real_sum_interval'],q['real_sum']);ov(p['reciprocal_sum_interval'],q['reciprocal_sum'])
 src=[(s/f'SOURCE-{i}-{u}.json').read_bytes() for s in S for u in ('main','pin')]
 assert all(z==src[0] for z in src) and hashlib.sha256(src[0]).hexdigest()==ro[i]['sha']==a['source_sha'] and G(src[0])==ro[i]['git']==a['source_git']
 z=json.loads(src[0]);assert z['instance_id']==key and z['model']=='HEG3D' and z['n_sites']==N and z['params']==ro[i]['params'] and z['boundary']==a['boundary']=='P' and a['twist']=='Gamma' and z['lattice']==a['lattice']
 l=L[key];assert N==a['N']==a['factor']==int(l['storage_per_physical_factor']) and F(l['physical_lower_exact'])==F(a['active_lower'])==F(rec['physical_lower']) and F(l['storage_total_lower_exact'])==F(a['raw_lower'])==F(rec['raw_lower'])==N*F(rec['physical_lower'])
 u=[]
 for w in (a,b):
  iv=I(w['proof']['U_total_interval']);ep=I(w['proof']['U_physical_interval']);assert ep==(iv[0]/N,iv[1]/N) and F(w['active_lower'])<=ep[0]
  tick=F(math.ceil(iv[1]*10**10),10**10);assert tick==F(w['upper_total']) and tick/N==F(w['upper_physical'])
  assert w['negative']==(tick<0);u.append(tick)
 assert u[0]==u[1]==F(rec['raw_upper']) and u[0]/N==F(rec['physical_upper']) and rec['negative']==(u[0]<0) and a['status']=='PASS'
 h=ov(p['U_physical_interval'],q['U_physical_interval']);maxh=max(maxh,h)
 assert F(rec['hull'])==h and rec['hull_float']==float(h) and rec['intervals']==[list(map(str,I(v['U_physical_interval']))) for v in (p,q)] and rec['row_shas']==[H(s/f'ROW-{i}.json') for s in S]
 count+=rec['negative']; print(key,'factor',N,'raw tick',u[0],'physical',u[0]/N,'hull',float(h),'negative',rec['negative'])
assert count==2;print('PASS first upper 4; 2 negative, 2 positive coverage-only; largest hull',float(maxh))
