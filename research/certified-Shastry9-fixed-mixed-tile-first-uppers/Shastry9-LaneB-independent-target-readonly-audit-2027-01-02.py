import pathlib,json,hashlib,tarfile,io,re,ast
from fractions import Fraction as F
from collections import Counter
from itertools import combinations
S=pathlib.Path('/tmp/Shastry9-LaneB-actual-20270102');R=pathlib.Path('/tmp/Shastry9-root-native-20270102/B');D=pathlib.Path('/tmp/Shastry9-B-parent-direct-20270102')
H=lambda b:hashlib.sha256(b).hexdigest();h=lambda p:H(p.read_bytes());J=lambda p:json.loads(p.read_bytes());canon=lambda o:(json.dumps(o,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def graph(L,bc):
 def idx(x,y):return (x%L)*L+y%L
 def edge(x,y,X,Y):return [*sorted((idx(x,y),idx(X,Y))),1]
 lim=L if bc=='P' else L-1
 a=[edge(x,y,x+1,y) for x in range(lim) for y in range(L)]+[edge(x,y,x,y+1) for x in range(L) for y in range(lim)]
 b=[edge(x,y,x+1,y+1) if x%2==0 else edge(x+1,y,x,y+1) for x in range(lim) for y in range(lim) if (x+y)%2==(0 if bc=='P' else 1)]
 return sorted(a),sorted(b)
def triangles(L,bc,nn,dd):
 es={tuple(v[:2]) for v in nn};adj=[set()for _ in range(L*L)]
 for u,v in es:adj[u].add(v);adj[v].add(u)
 t=[];ar=Counter();tips=[0]* (L*L)
 for u,v,_ in dd:
  c=sorted(adj[u]&adj[v]);assert len(c)==2
  for k in c:t.append([u,v,k]);tips[k]+=1;ar[tuple(sorted((u,k)))]+=1;ar[tuple(sorted((v,k)))]+=1
 assert set(ar)<=es and set(ar.values())=={1}
 if bc=='P':assert set(ar)==es and set(tips)=={1}
 return t,tips,[list(v)for v in sorted(es-set(ar))]
def verify_local(v):
 n=v['n'];a=dict(v['amplitudes']);norm=sum(q*q for q in a.values());assert norm==v['norm']
 # Independent exchange-swap and Z action; Y inferred dot-X-Z.
 assert all(sum(w*w*(1-2*(k>>i&1))for k,w in a.items())==sum(w*a.get(k^(1<<i),0)for k,w in a.items())==0 for i in range(n))
 assert v['means']==[['0']*3 for _ in range(n)]
 pairs=[]
 for i,j in combinations(range(n),2):
  x=F(sum(w*a.get(k^(1<<i)^(1<<j),0)for k,w in a.items()),norm)
  z=F(sum(w*w*(1 if ((k>>i)^(k>>j))&1==0 else -1)for k,w in a.items()),norm)
  q=F(sum(w*(2*a.get(k^((1<<i)|(1<<j)) if ((k>>i)^(k>>j))&1 else k,0)-w)for k,w in a.items()),norm)
  pairs.append([i,j,[str(x),str(q-x-z),str(z)],str(q)])
 assert pairs==v['Pauli']
 if n==2:assert a=={1:1,2:-1} and pairs[0][-1]=='-3'
 else:assert a=={3:-1,5:2,6:-1,9:-1,10:2,12:-1} and all(F(q[-1])==(1 if q[1]-q[0]==2 else -2)for q in pairs)
def verify_row(v,z,donor,dep):
 L=z['L'];N=L*L;bc=z['metadata']['boundary'];j=F(str(z['metadata']['params']['J']));nn,dd=graph(L,bc)
 assert v['id']==z['id'] and v['N']==N and v['L']==L and v['boundary']==bc and F(v['J'])==j and F(v['Jd'])==1 and v['coords']==[[x,y]for x in range(L)for y in range(L)] and v['method']==z['method']
 assert v['nn']==nn and v['dimers']==dd and len(nn)==(2*N if bc=='P'else 2*L*(L-1)) and len(dd)==(N//2 if bc=='P'else ((L-1)**2-1)//2)
 k=0 if L==8 else (L//8)*8;off=int(bc=='P')
 def blk(x,y,w):return sorted(a*L+(b+off)%L for a in range(x,x+w)for b in range(y,y+w))
 blocks=[q[:2]for q in dd]if j==F(7,10)else [blk(x,y,8)for x in range(0,k,8)for y in range(0,k,8)]+[blk(x,y,2)for x in range(0,L,2)for y in range(0,L,2)if x>=k or y>=k]
 assert v['blocks']==blocks and sorted(i for b in blocks for i in b)==list(range(N));loc={q:i for i,b in enumerate(blocks)for q in b}
 cls=[[u,w,key,loc[u],loc[w]]for key,es in [('NN',nn),('D',dd)]for u,w,_ in es];assert cls==v['edge_classes']
 cnt=[(sum(c[2]=='NN' and c[3]==c[4]==i for c in cls),sum(c[2]=='D' and c[3]==c[4]==i for c in cls))for i in range(len(blocks))]
 assert all(q=={2:(0,1),4:(4,0),64:(112,24)}[len(b)]for q,b in zip(cnt,blocks))
 p=v['proof'];assert p['block_census']==[list(q)for q in cnt];verify_local(p['local_singlet']);verify_local(p['local_plaquette'])
 ts,tip,unused=triangles(L,bc,nn,dd);assert (ts,tip,unused)==(p['triangles'],p['tip_counts'],p['unused_nn'])
 if bc=='O':
  M=2*L;pn,pd=graph(M,'P');triangles(M,'P',pn,pd)
  emb=p['open_embedding'];assert emb['torus_side']==M and emb['periodic_nn']==len(pn)and emb['periodic_dimers']==len(pd)
  mm=[[(x+a)*M+(y+b+1)%M for x in range(L)for y in range(L)]for a in (0,L)for b in (0,L)]
  assert emb['maps']==mm and sorted(i for q in mm for i in q)==list(range(M*M))
  for mp in mm:
   inv={i:k for k,i in enumerate(mp)}
   for es,want in ((pn,nn),(pd,dd)):assert sorted([*sorted((inv[u],inv[w])),1]for u,w,_ in es if u in inv and w in inv)==want
 else:assert p['open_embedding'] is None
 assert p['donor']==donor and p['donor_dependency']==dep
 U=sum((64*F(donor['physical_upper'])if len(b)==64 else -2*j if len(b)==4 else F(-3,4) for b in blocks),F(0));u=U/N
 assert v['factor']==4*N and F(v['raw_lower'])==4*N*F(v['active_lower']) and F(v['active_lower'])==F(z['lower']['physical_lower_exact'])<=u and F(v['upper_physical'])==u and F(v['upper_total'])==4*U and v['status']=='PASS'
 cf=F(-41,100)if j==F(4,5)else None;assert v['class_floor']==(str(cf)if cf is not None else None)and v['class_exclusion']==(cf is not None and u<cf)
 t=max(F(0),(-F(3,4)*len(dd)-F(3,4)*j*len(unused)-U)/((2*j-1)*len(dd)));assert F(v['triplet_lower'])==t<=1
 return dict(id=v['id'],N=N,nn=len(nn),D=len(dd),blocks=Counter(map(len,blocks)),triangles=len(ts),unused=len(unused),U=str(u),triplet=str(t))
def archive():
 b=(S/'DONOR-independent-audit.tar.gz').read_bytes();assert H(b)=='096f3dd7861a22209c587fa9ad1722f79a3cc8d779f5a0818f8c73a7ec361bc0'
 with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz')as t:
  mm=t.getmembers();assert len(mm)==9 and all(m.isfile()for m in mm);d={m.name:t.extractfile(m).read()for m in mm}
 assert len(d)==9 and H(d['SHA256SUMS'])=='7b5570dae001a1b2e9610a9fa1ea263f0746982c8052331adfad385775b49765'
 for l in d['SHA256SUMS'].decode().splitlines():
  x,y=l.split('  ');assert H(d[y])==x
 assert d['witness.json']==(S/'DONOR-witness.json').read_bytes()
 w=json.loads(d['witness.json']);r=w['result'];assert w['pp']==1 and w['coefficients']['-1']==w['coefficients']['1'] and w['source_sha']=='08740b361090ec03c623c1a2969dba6a8fb878f2861cabc3f51c7db307ade699'
 assert F(r['energy'])/(1280*F(r['norm']))==F(r['raw'])<=F(r['upper'])<F(r['raw'])+F(1,10**9)
 for k in ['fresh_crt.log','independent.log']:
  l=d[k].decode().splitlines();assert l[0]=='frozen first pair parity 1' and l[1].split()[1:5]==[r[x]for x in ('norm','energy','raw','upper')] and l[2].startswith('PASS ')
 return dict(archive_sha=H(b),manifest_sha=H(d['SHA256SUMS']),witness_git=hashlib.sha1(b'blob '+str(len(d['witness.json'])).encode()+b'\0'+d['witness.json']).hexdigest(),independent_log_sha=H(d['independent.log']),fresh_crt_log_sha=H(d['fresh_crt.log']))

def main():
 dep=archive();w=J(S/'DONOR-witness.json')['result'];d=dict(status='ARCHIVED-INDEPENDENT',n_sites=64,norm=w['norm'],numerator=str(F(w['energy'])/5),physical_upper=w['upper'],raw_per_site=str(4*F(w['upper'])),Sz='0',flip=1)
 rr=J(S/'ROSTER.json')['rows']; g=J(S/'TARGET.json');assert len(rr)==len(g['rows'])==g['qualified_count']==9 and g['status']=='PASS'
 import csv
 low={v['instance']:v for v in csv.DictReader((S/'CURRENT-LOWER.csv').open())};up={m for l in (S/'CURRENT-UPPER.md').read_text().splitlines()if l.startswith('|')for m in re.findall(r'[A-Za-z0-9_-]+/[A-Za-z0-9_.-]+',l.split('|')[1])}
 out=[]
 for i,(m,z) in enumerate(zip(g['rows'],rr)):
  b=(S/f'SOURCE-{i}-main.json').read_bytes();assert b==(S/f'SOURCE-{i}-pin.json').read_bytes()==(S/f'SOURCE-{i}-historical.json').read_bytes() and len(b)==z['source_bytes']
  gh=hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest();assert gh==z['official_git']==z['main_pin']==z['historical_pin'] and {k:v for k,v in json.loads(b).items()if k!='rows'}==z['metadata']
  assert z['id']not in up and all(low[z['id']][k]==v for k,v in z['lower'].items())
  f=S/f'ROW-{i}.json';v=J(f);assert m['id']==v['id']==z['id'] and v['source_git']==gh and v['source_sha']==H(b)and m['row_sha']==h(f)and m['bytes']==f.stat().st_size and all(m[k]==v[k]for k in ('id','status','upper_total','upper_physical','class_exclusion','triplet_lower'))
  assert F(v['raw_lower'])==F(z['lower']['storage_total_lower_exact']) and F(z['lower']['storage_per_physical_factor'])==4*z['L']**2
  out.append(verify_row(v,z,d,dep))
 n=J(R/'TARGET-NATIVE.json');a=J(S/'AUTH-TARGET.json');r=J(R/'TARGET-root-receipt.json');o=J(D/'TARGET-DIRECT-NATIVE.json');act=J(R/'TARGET-ACTOR-OBSERVED.json');ga=J(S/'AUTH-GENERIC.json');gn=J(R/'GENERIC-NATIVE.json');gg=J(S/'GENERIC.json')
 assert n['status']==r['status']==o['status']==act['status']=='PASS' and n['native_exit']==o['exit_code']==act['exit_code']==0 and n['guard_stop']==o['guard_stop']==None and n['remaining_processes']==o['remaining_processes']==[] and n['samples']>0 and o['samples']>0
 cl=['start_ns','start_mono_ns','hard_ns','hard_mono_ns'];assert all(n[k]==r[k]==a[k]==ga[k]==gn[k]==o['clock'][k] for k in cl) and a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9
 assert a['start_ns']<gn['observed_exit_epoch_ns']<n['launch_epoch_ns']<n['observed_exit_epoch_ns']<=o['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<gn['observed_exit_monotonic_ns']<n['launch_mono_ns']<n['observed_exit_monotonic_ns']<=o['observed_exit_monotonic_ns']<a['hard_mono_ns']
 assert a['hard_ns']-n['launch_epoch_ns']>gg['qualification_ns'] and a['hard_mono_ns']-n['launch_mono_ns']>gg['qualification_ns']
 assert r['native_sha']==h(R/'TARGET-NATIVE.json') and r['result_sha']==h(S/'TARGET.json') and r['authorization_sha']==h(S/'AUTH-TARGET.json')==n['auth_sha']
 assert n['monitor_sha']==h(R/'TARGET-MONITOR.jsonl')and o['monitor_sha']==h(D/'TARGET-MONITOR.jsonl')and act['disposition_sha']==h(R/'TARGET-DISPOSITION.json')
 assert n['stdout_sha']==h(S/'TARGET.stdout') and n['stderr_sha']==h(S/'TARGET.stderr') and o['stdout_sha']==h(D/'TARGET.stdout') and o['stderr_sha']==h(D/'TARGET.stderr')
 assert max(n['peak_AS'],n['peak_RSS'],n['aggregate_HWM'],o['peak_AS_bytes'],o['peak_RSS_bytes'],o['wait4_HWM_bytes']+o['root_parent_HWM_bytes'])<128<<20 and max(n['peak_scratch'],o['peak_owned_bytes'])<14<<20
 for name,cnt in [('GENERIC-FINAL.sha256',59),('PRELOCK-TARGET.sha256',61),('TARGET-FINAL.sha256',75)]:
  f={k:v for v,k in (l.split('  ')for l in (S/name).read_text().splitlines())};assert len(f)==cnt and all(h(S/k)==v for k,v in f.items())
 assert a['generic_final_sha']==h(S/'GENERIC-FINAL.sha256') and a['generic_review_sha']==h(S/'GENERIC-REVIEW.md') and a['generic_root_receipt_sha']==h(S/'GENERIC-root-receipt.json') and a['prelock_sha']==h(S/'PRELOCK-TARGET.sha256')
 assert all(m['bytes']<=max(v['bytes']for v in gg['pilots']) for m in g['rows'])
 print(json.dumps(dict(status='PASS',scope='B target only',out=out,final_sha=h(S/'TARGET-FINAL.sha256'),native_sha=h(R/'TARGET-NATIVE.json'),parent_sha=h(D/'TARGET-DIRECT-NATIVE.json'),finish_epoch=n['observed_exit_epoch_ns'],hard_epoch=a['hard_ns']),sort_keys=True,default=dict))
main()
