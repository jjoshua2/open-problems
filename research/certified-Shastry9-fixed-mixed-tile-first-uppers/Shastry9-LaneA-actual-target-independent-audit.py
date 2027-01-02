
import pathlib,json,hashlib,tarfile,io,itertools,re,os,stat
from fractions import Fraction as F
from decimal import Decimal
S=pathlib.Path('/tmp/Shastry9-LaneA-actual-20270102');R=pathlib.Path('/tmp/Shastry9-root-native-20270102/A');O=pathlib.Path('/tmp/Shastry9-A-parent-direct-20270102')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def hh(b):return hashlib.sha256(b).hexdigest()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def J(p):return json.loads(p.read_bytes())
def canon(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def manifest(p,n):
 d={}
 for l in p.read_text().splitlines():
  h,k=l.split('  ');assert k not in d and re.fullmatch('[0-9a-f]{64}',h);d[k]=h
 assert len(d)==n and all(sha(S/k)==h and (S/k).stat().st_nlink==1 and stat.S_ISREG((S/k).lstat().st_mode)for k,h in d.items())
 return d

m=manifest(S/'PRELOCK-TARGET.sha256',61);fm=manifest(S/'TARGET-FINAL.sha256',75)
assert set(fm)==set(m)|{'PRELOCK-TARGET.sha256','AUTH-TARGET.json','TARGET.stdout','TARGET.stderr','TARGET.json'}|{f'ROW-{i}.json'for i in range(9)}
assert set(x.name for x in S.iterdir())==set(fm)|{'TARGET-FINAL.sha256'}
gm=manifest(S/'GENERIC-FINAL.sha256',59);assert set(m)==set(gm)|{'GENERIC-FINAL.sha256','GENERIC-REVIEW.md'} and all(m[k]==v for k,v in gm.items())
a=J(S/'AUTH-TARGET.json');ga=J(S/'AUTH-GENERIC.json');n=J(R/'TARGET-NATIVE.json');o=J(O/'TARGET-DIRECT-NATIVE.json');rr=J(R/'TARGET-root-receipt.json');act=J(R/'TARGET-ACTOR-OBSERVED.json');g=J(S/'TARGET.json')
assert a['checker_sha']==m['checker.py']=='5d3ee9ecb75acc9c3f121d3bcfa3ec08dd2c7a06b48ee9b98d184acb008a9523' and a['ownership_sha']==m['OWNERSHIP.json'] and a['review_sha']==m['SOURCE-REVIEW.md']
assert a['prelock_sha']==sha(S/'PRELOCK-TARGET.sha256')==n['prelock_sha'] and n['auth_sha']==sha(S/'AUTH-TARGET.json')
assert a['generic_final_sha']==sha(S/'GENERIC-FINAL.sha256') and a['generic_review_sha']==sha(S/'GENERIC-REVIEW.md') and a['generic_root_receipt_sha']==sha(S/'GENERIC-root-receipt.json')
assert n['native_exit']==0 and type(n['native_exit'])is int and n['guard_stop']is None and not n['remaining_processes']and o['exit_code']==0 and type(o['exit_code'])is int and o['guard_stop']is None and not o['remaining_processes']
assert n['status']==rr['status']==o['status']==act['status']==g['status']=='PASS'
assert rr['native_sha']==sha(R/'TARGET-NATIVE.json') and rr['result_sha']==sha(S/'TARGET.json') and act['disposition_sha']==sha(R/'TARGET-DISPOSITION.json')==o['disposition_sha']
disp=J(R/'TARGET-DISPOSITION.json');assert disp['final_sha']==sha(S/'TARGET-FINAL.sha256') and disp['native_sha']==rr['native_sha']
assert sha(R/'TARGET-MONITOR.jsonl')==n['monitor_sha'] and sha(O/'TARGET-MONITOR.jsonl')==o['monitor_sha']
for name in ('stdout','stderr'):
 assert sha(S/f'TARGET.{name}')==n[name+'_sha'] and sha(O/f'TARGET.{name}')==o[name+'_sha']
assert not (S/'TARGET.stderr').read_bytes() and not (O/'TARGET.stderr').read_bytes()
clk=('start_ns','start_mono_ns','hard_ns','hard_mono_ns');assert all(a[k]==n[k]==ga[k]==o['clock'][k]for k in clk) and a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9
for k1,k2,k3 in [('start_ns','hard_ns','observed_exit_epoch_ns'),('start_mono_ns','hard_mono_ns','observed_exit_monotonic_ns')]:assert a[k1]<=n[k3]<=o[k3]<a[k2]
for p,v,ks,pk in [(R/'TARGET-MONITOR.jsonl',n,['AS','RSS','owned_bytes'],['peak_AS','peak_RSS','peak_scratch']),(O/'TARGET-MONITOR.jsonl',o,['as_bytes','rss_bytes','owned_bytes'],['peak_AS_bytes','peak_RSS_bytes','peak_owned_bytes'])]:
 x=[json.loads(y)for y in p.read_text().splitlines()];assert len(x)==v['samples']>0 and all(a0['epoch_ns']<=b['epoch_ns'] and a0['mono_ns']<=b['mono_ns']for a0,b in zip(x,x[1:]));assert all(max(r[k]for r in x)==v[h]for k,h in zip(ks,pk));assert v[pk[0]]<=128*2**20 and v[pk[1]]<128*2**20 and v[pk[2]]<14*2**20
assert n['aggregate_HWM']<128*2**20 and o['wait4_HWM_bytes']+o['root_parent_HWM_bytes']<128*2**20
assert g['qualified_count']==len(g['rows'])==9
import csv
ro=J(S/'ROSTER.json')['rows'];l={r['instance']:r for r in csv.DictReader((S/'CURRENT-LOWER.csv').read_text().splitlines())};upper=(S/'CURRENT-UPPER.md').read_text()
generic=J(S/'GENERIC-PILOT.json');donor=generic['donor_dependency']['receipt'];cap=max(x['bytes']for x in J(S/'GENERIC.json')['pilots'])
assert F(donor['numerator'])/(1280*F(donor['norm']))<=F(donor['physical_upper'])<F(donor['numerator'])/(1280*F(donor['norm']))+F(1,10**9)
print('custody target native',sha(R/'TARGET-NATIVE.json'),'outer',sha(O/'TARGET-DIRECT-NATIVE.json'))
def graph(L,bc):
 # independently rederive from unordered pairs, classify signed modular displacement
 C=[(i//L,i%L)for i in range(L*L)];N=[];D=[];P=bc=='P'
 for u,(x,y) in enumerate(C):
  for v in range(u+1,len(C)):
   X,Y=C[v];dx=X-x;dy=Y-y
   if P:dx=-1 if dx==L-1 else 1 if dx==1-L else dx;dy=-1 if dy==L-1 else 1 if dy==1-L else dy
   if abs(dx)+abs(dy)==1:N.append([u,v,1])
   elif abs(dx)==abs(dy)==1:
    xx,yy,s=(x,y,dy)if dx==1 else(X,Y,-dy)
    if yy%2==(0 if P else 1) and s==(-1)**xx:D.append([u,v,1])
 return N,D
def tris(L,bc,nn,dd):
 A=[set()for _ in range(L*L)];ee={tuple(x[:2])for x in nn}
 for x,y,z in nn:A[x].add(y);A[y].add(x)
 tri=[];used=[]
 for x,y,z in dd:
  k=sorted(A[x]&A[y]);assert len(k)==2
  for i in k:tri.append([x,y,i]);used.extend([tuple(sorted((x,i))),tuple(sorted((y,i)))])
 assert len(set(used))==len(used)==4*len(dd) and set(used)<=ee
 if bc=='P':assert len(used)==len(nn) and sorted(x[-1]for x in tri)==list(range(L*L))
 a=set(used);return tri,[x for x in nn if tuple(x[:2])not in a]
def local(v,n,p):
 a={i:k for i,k in v};norm=sum(k*k for k in a.values());assert norm==p['norm'] and p['amplitudes']==sorted(v)
 for i in range(n):
  sx=sum(w*a.get(k^(1<<i),0)for k,w in a.items());sz=sum(w*w*(1-2*((k>>i)&1))for k,w in a.items());sy=sum(w*a.get(k^(1<<i),0)*(1-2*((k>>i)&1))for k,w in a.items());assert sx==sz==sy==0
 pairs=[]
 for i,j in itertools.combinations(range(n),2):
  zz=sum(w*w*(1-2*((k>>i)&1))*(1-2*((k>>j)&1))for k,w in a.items())
  xx=sum(w*a.get(k^(1<<i)^(1<<j),0)for k,w in a.items())
  yy=-sum(w*a.get(k^(1<<i)^(1<<j),0)*(1-2*((k>>i)&1))*(1-2*((k>>j)&1))for k,w in a.items())
  pairs.append([i,j,str(F(xx+yy+zz,norm))])
 assert pairs==p['pair_pauli']

count=0
for i,z in enumerate(g['rows']):
 f=S/f'ROW-{i}.json';r=J(f);p=r['proof'];v=ro[i];L=r['L'];bc=r['boundary'];N=L*L;j=F(r['J'])
 assert z==dict(id=r['id'],row_sha=sha(f),bytes=f.stat().st_size,upper_total=r['upper_total'],upper_physical=r['upper_physical'],status=r['status'],class_exclusion=r['class_exclusion'],triplet_lower=r['triplet_lower']) and r['status']=='PASS' and z['bytes']<=cap
 src=(S/f'SOURCE-{i}-main.json').read_bytes();assert src==(S/f'SOURCE-{i}-pin.json').read_bytes()==(S/f'SOURCE-{i}-historical.json').read_bytes() and git(src)==v['official_git']==r['source_git'] and hh(src)==r['source_sha'] and len(src)==v['source_bytes']
 x=json.loads(src,parse_float=Decimal);meta={k:w for k,w in x.items()if k!='rows'};assert meta==json.loads(json.dumps(v['metadata']),parse_float=Decimal) and r['id']==v['id']==x['instance_id'] and N==x['n_sites'] and bc==x['boundary'] and j==F(x['params']['J']) and F(x['params']['Jd'])==1
 assert all(l[r['id']][k]==w for k,w in v['lower'].items()) and not any(line.startswith('| '+r['id']+' |')for line in upper.splitlines())
 assert r['factor']==4*N and r['method']==v['method'] and r['active_lower']==v['lower']['physical_lower_exact'] and r['raw_lower']==v['lower']['storage_total_lower_exact']
 nn,dd=graph(L,bc);assert nn==r['nn'] and dd==r['dimers'];tri,unused=tris(L,bc,nn,dd);assert tri==p['triangles'] and unused==p['unused_axial']
 assert r['coords']==[[x,y]for x in range(L)for y in range(L)]
 blocks=r['blocks'];assert sorted(x for b in blocks for x in b)==list(range(N))
 offset=int(bc=='P');k=8*(L//8)if i>0 and i<7 else 0
 blk=lambda x,y,d:sorted((x+a)*L+(y+b+offset)%L for a in range(d)for b in range(d))
 if i>=7:assert blocks==[z[:2]for z in dd]
 else:assert blocks==[blk(x,y,8)for x in range(0,k,8)for y in range(0,k,8)]+[blk(x,y,2)for x in range(0,L,2)for y in range(0,L,2)if x>=k or y>=k]
 owner={x:b for b,X in enumerate(blocks)for x in X};c=[[len(b),0,0]for b in blocks];cls=[]
 for t,es in enumerate((nn,dd),1):
  for u,v,w0 in es:
   a,b=owner[u],owner[v];cls.append([u,v,'NN'if t==1 else 'D',a,b])
   if a==b:c[a][t]+=1
 assert c==p['block_counts'] and cls==r['edge_classes'] and all((n,a,b)in ((64,112,24),(4,4,0),(2,0,1))for n,a,b in c)
 local([[1,1],[2,-1]],2,p['local_singlet']);local([[3,-1],[5,2],[6,-1],[9,-1],[10,2],[12,-1]],4,p['local_plaquette'])
 assert p['donor_receipt']==donor;tile=F(donor['physical_upper'])
 energies=[64*tile if n==64 else -2*j if n==4 else F(-3,4)for n,a,b in c];U=sum(energies,F(0));assert list(map(str,energies))==p['block_energies'] and F(p['physical_total'])==U and F(r['upper_physical'])==U/N and F(r['upper_total'])==4*U and r['factor']==4*N and F(r['raw_lower'])==r['factor']*F(r['active_lower']) and F(r['active_lower'])<=U/N
 ex=(j==F(4,5)and U/N<F(-41,100));assert r['class_floor']==('-41/100'if j==F(4,5)else None)and r['class_exclusion']==ex;count+=ex
 t=max(F(0),(-F(3,4)*len(dd)-F(3,4)*j*len(unused)-U)/((2*j-1)*len(dd)));assert F(r['triplet_lower'])==t<=1 and p['dimer_count']==len(dd)and p['unused_count']==len(unused)
 if bc=='O':
  e=p['embedding'];LL=e['side'];assert LL==2*L;PN,PD=graph(LL,'P');assert PN==e['nn'] and PD==e['dimers'];T,U0=tris(LL,'P',PN,PD);assert T==e['triangles'] and U0==e['unused']==[]
  assert sorted(a for z in e['maps']for a in z)==list(range(LL*LL))
  for m in e['maps']:
   I={x:k for k,x in enumerate(m)}
   for P0,E0 in [(PN,nn),(PD,dd)]:assert sorted([min(I[x],I[y]),max(I[x],I[y]),s]for x,y,s in P0 if x in I and y in I)==E0
 else:assert p['embedding'] is None
 print('row',i,'full proof PASS')
assert count==6
print('all9 actual independent read-only PASS; class exclusion census6; no B access')
