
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
m=manifest(S/'PRELOCK-GENERIC.sha256',51);fm=manifest(S/'GENERIC-FINAL.sha256',59)
assert set(fm)==set(m)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC.json','GENERIC-PILOT.json','GENERIC-monitor.json','GENERIC-root-receipt.json'}
assert set(x.name for x in S.iterdir())==set(fm)|{'GENERIC-FINAL.sha256'}
common={k:h for h,k in (l.split('  ')for l in pathlib.Path('/tmp/Shastry9-common-manifest.sha256').read_text().splitlines())};assert len(common)==48 and all(m[k]==h for k,h in common.items())
a=J(S/'AUTH-GENERIC.json');n=J(R/'GENERIC-NATIVE.json');o=J(O/'GENERIC-DIRECT-NATIVE.json');g=J(S/'GENERIC.json');rr=J(S/'GENERIC-root-receipt.json');act=J(R/'GENERIC-ACTOR-OBSERVED.json')
assert a['checker_sha']==m['checker.py']=='5d3ee9ecb75acc9c3f121d3bcfa3ec08dd2c7a06b48ee9b98d184acb008a9523' and a['ownership_sha']==m['OWNERSHIP.json'] and a['review_sha']==m['SOURCE-REVIEW.md']
assert a['prelock_sha']==sha(S/'PRELOCK-GENERIC.sha256')==n['prelock_sha'] and n['auth_sha']==sha(S/'AUTH-GENERIC.json')==rr['authorization_sha']
assert n['native_exit']==0 and type(n['native_exit'])is int and n['guard_stop'] is None and not n['remaining_processes']and o['exit_code']==0 and type(o['exit_code'])is int and o['guard_stop'] is None and not o['remaining_processes']
assert n['status']==rr['status']==o['status']==act['status']==g['status']=='PASS'
assert rr['native_sha']==sha(R/'GENERIC-NATIVE.json') and rr['result_sha']==sha(S/'GENERIC.json') and act['disposition_sha']==sha(R/'GENERIC-DISPOSITION.json')==o['disposition_sha']
disp=J(R/'GENERIC-DISPOSITION.json');assert disp['final_sha']==sha(S/'GENERIC-FINAL.sha256') and disp['native_sha']==rr['native_sha']
assert sha(R/'GENERIC-MONITOR.jsonl')==n['monitor_sha']==sha(S/'GENERIC-monitor.json') and sha(O/'GENERIC-MONITOR.jsonl')==o['monitor_sha']
for name in ('stdout','stderr'):
 assert sha(S/f'GENERIC.{name}')==n[name+'_sha'] and sha(O/f'GENERIC.{name}')==o[name+'_sha']
assert not (S/'GENERIC.stderr').read_bytes() and not (O/'GENERIC.stderr').read_bytes()
clk=('start_ns','start_mono_ns','hard_ns','hard_mono_ns')
assert all(a[k]==n[k]==rr[k]==o['clock'][k]for k in clk) and a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9
for k1,k2,k3 in [('start_ns','hard_ns','observed_exit_epoch_ns'),('start_mono_ns','hard_mono_ns','observed_exit_monotonic_ns')]:assert a[k1]<=n[k3]<=o[k3]<a[k2]
assert rr['elapsed_ns']==max(n['observed_exit_epoch_ns']-a['start_ns'],n['observed_exit_monotonic_ns']-a['start_mono_ns'])<60*10**9
for p,v,ks,pk in [(R/'GENERIC-MONITOR.jsonl',n,['AS','RSS','owned_bytes'],['peak_AS','peak_RSS','peak_scratch']),(O/'GENERIC-MONITOR.jsonl',o,['as_bytes','rss_bytes','owned_bytes'],['peak_AS_bytes','peak_RSS_bytes','peak_owned_bytes'])]:
 x=[json.loads(y)for y in p.read_text().splitlines()];assert len(x)==v['samples']>0 and all(a0['epoch_ns']<=b['epoch_ns'] and a0['mono_ns']<=b['mono_ns']for a0,b in zip(x,x[1:]));assert all(max(r[k]for r in x)==v[h]for k,h in zip(ks,pk));assert v[pk[0]]<=128*2**20 and v[pk[1]]<128*2**20 and v[pk[2]]<14*2**20
assert n['aggregate_HWM']<128*2**20 and o['wait4_HWM_bytes']+o['root_parent_HWM_bytes']<128*2**20
tim=g['pilots'];q=18*max(v['proof_ns']for v in tim)+36*max(v['ingress_ns']for v in tim)+18*max(v['writer_ns']for v in tim)+10**10
assert q==g['qualification_ns']==rr['qualification_ns'] and rr['elapsed_ns']+q<120*10**9
proj=sum((S/k).stat().st_size for k in set(m)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC-PILOT.json'})+9*max(v['bytes']for v in tim)+65536
assert proj==g['projected_bytes']<14*2**20
assert g['pilot_sha']==sha(S/'GENERIC-PILOT.json') and g['pilot_bytes']==(S/'GENERIC-PILOT.json').stat().st_size
raw=J(S/'GENERIC-PILOT.json');ctrl=J(S/'CONTROLS.json')['controls'];assert len(ctrl)==30 and [z['name']for z in ctrl]==g['controls'] and len(raw['control_evidence'])==30
for x,z in zip(raw['control_evidence'],ctrl):assert x==dict(name=z['name'],expected=z['expected'],actual=z['expected'],status='PASS',subchecks=[] if z['expected']=='ACCEPT'else[z['expected']])
dep=raw['donor_dependency'];arc=(S/'DONOR-independent-audit.tar.gz').read_bytes();assert hh(arc)==dep['archive_sha']=='096f3dd7861a22209c587fa9ad1722f79a3cc8d779f5a0818f8c73a7ec361bc0'
with tarfile.open(fileobj=io.BytesIO(arc),mode='r:gz')as t:
 z={v.name:t.extractfile(v).read()for v in t if v.isfile()};assert len(z)==9
manifest0={k:h for h,k in (l.split('  ')for l in z['SHA256SUMS'].decode().splitlines())};assert set(manifest0)==set(z)-{'SHA256SUMS'} and all(hh(z[k])==h for k,h in manifest0.items())and hh(z['SHA256SUMS'])==dep['manifest_sha'] and manifest0==dep['members']
w=json.loads(z['witness.json']);v=w['result'];assert git(z['witness.json'])=='da5700bf2f6d4bfaacafdf476d8216f1f72ca9a6' and z['witness.json']==(S/'DONOR-witness.json').read_bytes() and w['pp']==1 and w['source_sha']==dep['q_sha']
for k in ('fresh_crt.log','independent.log'):
 l=z[k].decode().splitlines();assert [x.split()[1:5]for x in l if x.startswith('EXACT ')]==[[v['norm'],v['energy'],v['raw'],v['upper']]] and any(x.startswith('PASS ')for x in l)
d=dep['receipt'];assert F(d['numerator'])/(1280*F(d['norm']))==F(v['raw']) and F(d['physical_upper'])==F(v['upper']) and d['flip']==1 and d['Sz']=='0'
print('custody PASS static51 GFINAL59; native',sha(R/'GENERIC-NATIVE.json'),'outer',sha(O/'GENERIC-DIRECT-NATIVE.json'),'Q',q,'elapsed',rr['elapsed_ns'],'projection',proj)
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
for i,z in enumerate(raw['records']):
 r=z['row'];p=r['proof'];L=r['L'];bc=r['boundary'];N=L*L;j=F(r['J'])
 fixture=(S/f'FIXTURE-{i}-main.json').read_bytes();assert fixture==(S/f'FIXTURE-{i}-pin.json').read_bytes()==z['main'].encode()==z['pin'].encode() and len(fixture)==z['source_bytes'] and git(fixture)==z['source_git']==r['source_git'] and hh(fixture)==z['source_sha']==r['source_sha'] and z['roster']==J(S/'FIXTURE-ROSTER.json')[i]
 assert len(canon(r))==tim[i]['bytes'] and L==22 and j==F(4,5) and N==484
 nn,dd=graph(L,bc);assert nn==r['nn'] and dd==r['dimers'];tri,unused=tris(L,bc,nn,dd);assert tri==p['triangles'] and unused==p['unused_axial']
 assert r['coords']==[[x,y]for x in range(L)for y in range(L)]
 blocks=r['blocks'];assert sorted(x for b in blocks for x in b)==list(range(N))
 # Verify exact geometric partition; no edge classified cross when within same factor.
 offset=int(bc=='P');k=8*(L//8)
 blk=lambda x,y,d:sorted((x+a)*L+(y+b+offset)%L for a in range(d)for b in range(d))
 assert blocks==[blk(x,y,8)for x in range(0,k,8)for y in range(0,k,8)]+[blk(x,y,2)for x in range(0,L,2)for y in range(0,L,2)if x>=k or y>=k]
 owner={x:b for b,X in enumerate(blocks)for x in X};c=[[len(b),0,0]for b in blocks];cls=[]
 for t,es in enumerate((nn,dd),1):
  for u,v,w0 in es:
   a,b=owner[u],owner[v];cls.append([u,v,'NN'if t==1 else 'D',a,b])
   if a==b:c[a][t]+=1
 assert c==p['block_counts'] and cls==r['edge_classes'] and all((n,a,b)in ((64,112,24),(4,4,0))for n,a,b in c)
 local([[1,1],[2,-1]],2,p['local_singlet']);local([[3,-1],[5,2],[6,-1],[9,-1],[10,2],[12,-1]],4,p['local_plaquette'])
 assert p['donor_receipt']==J(S/'FIXTURE-DONOR.json');v=p['donor_receipt'];tile=F(v['physical_upper']);assert F(v['numerator'])/F(v['norm'])/256==tile
 energies=[64*tile if n==64 else -2*j for n,a,b in c];U=sum(energies,F(0));assert list(map(str,energies))==p['block_energies'] and F(p['physical_total'])==U and F(r['upper_physical'])==U/N and F(r['upper_total'])==4*U and r['factor']==4*N and F(r['raw_lower'])==r['factor']*F(r['active_lower']) and F(r['active_lower'])<=U/N
 assert r['class_floor']=='-41/100'and r['class_exclusion']==(U/N<F(-41,100));t=max(F(0),(-F(3,4)*len(dd)-F(3,4)*j*len(unused)-U)/((2*j-1)*len(dd)));assert F(r['triplet_lower'])==t<=1 and p['dimer_count']==len(dd)and p['unused_count']==len(unused)
 if bc=='O':
  e=p['embedding'];LL=e['side'];assert LL==2*L;PN,PD=graph(LL,'P');assert PN==e['nn'] and PD==e['dimers'];T,U0=tris(LL,'P',PN,PD);assert T==e['triangles'] and U0==e['unused']==[]
  assert sorted(a for z in e['maps']for a in z)==list(range(LL*LL))
  for m in e['maps']:
   I={x:k for k,x in enumerate(m)}
   for P0,E0 in [(PN,nn),(PD,dd)]:assert sorted([min(I[x],I[y]),max(I[x],I[y]),s]for x,y,s in P0 if x in I and y in I)==E0
 else:assert p['embedding'] is None
 print('pilot',i,bc,'NN',len(nn),'D',len(dd),'blocks',len(blocks),'all graph/physical/class/triplet PASS')
print('30 controls, no target access or checker rerun')
