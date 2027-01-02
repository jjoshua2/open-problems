import json, hashlib, math, itertools, pathlib, functools
from fractions import Fraction as F
from decimal import Decimal
P=pathlib.Path('/tmp/Molecule9-LaneA-actual-20270102'); R=pathlib.Path('/tmp/Molecule9-root-native-20270102/A'); X=pathlib.Path('/tmp/Molecule9-parent-direct-20270102')
def sha(b):return hashlib.sha256(b).hexdigest()
def H(p):return sha(p.read_bytes())
def J(p):return json.loads(p.read_bytes())
def C(v):return (json.dumps(v,sort_keys=True,separators=(',',':'))+'\n').encode()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def manifest(p,count):
 d={n:h for h,n in (x.split('  ') for x in p.read_text().splitlines())};assert len(d)==count and all(H(P/n)==h for n,h in d.items());return d
def overlap(x,y):
 assert x[0]<=x[1] and y[0]<=y[1] and max(x[0],y[0])<=min(x[1],y[1]),(x,y)
def contains(x,y): assert x[0]<=y[0]<=y[1]<=x[1],(x,y)
def V(v):return tuple(map(F,v))
D=2**320
def iv(lo,hi=None):
 lo=F(lo);hi=lo if hi is None else F(hi)
 return F(lo.numerator*D//lo.denominator,D),F(-(-hi.numerator*D//hi.denominator),D)
def add(x,y):return iv(x[0]+y[0],x[1]+y[1])
def neg(x):return -x[1],-x[0]
def sub(x,y):return add(x,neg(y))
def mul(x,y):
 a=[u*v for u in x for v in y];return iv(min(a),max(a))
def div(x,y):
 assert y[0]>0;return mul(x,iv(1/y[1],1/y[0]))
def sq(x):return iv(0 if x[0]<=0<=x[1] else min(a*a for a in x),max(a*a for a in x))
def sqrt(x):
 assert x[0]>=0
 a,b=[math.isqrt(t.numerator*D*D//t.denominator) for t in x];return F(a,D), F(b+(F(b*b,D*D)<x[1]),D)
def summ(x):
 a=iv(0)
 for b in x:a=add(a,b)
 return a
def atan(n):
 q=sum((F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(150)),F(0))
 return iv(q,q+F(1,301*n**301))
pi=sub(mul(iv(16),atan(5)),mul(iv(4),atan(239)));a=F(1,16);gam=2*a
def power(x,n):
 v=iv(x**(n//2));return mul(v,sqrt(iv(x))) if n%2 else v
def G(n):
 if n%2==0:return F(math.factorial(n//2-1)),0
 m=(n-1)//2;return F(math.factorial(2*m),4**m*math.factorial(m)),1
@functools.lru_cache(None)
def radial(l,n,b):
 p=2*l+n+1;q=2*l+3;u,pu=G(p);v,pv=G(q)
 z=div(mul(iv(u/v),power(gam,q)),power(gam+b,p))
 return mul(z,sqrt(pi)) if pu>pv else div(z,sqrt(pi)) if pu<pv else z
@functools.lru_cache(None)
def boyspt(t,k):
 assert 0<=t<=16
 # positive expansion with beta moments; independent of signed alternating A
 z=iv(1);ep=z;b=iv(F(1,2*k+1));s=b
 for j in range(1,151):
  z=mul(z,iv(t/j));ep=add(ep,z);b=mul(b,iv(F(2*j,2*j+2*k+1)));s=add(s,mul(z,b))
 nextz=mul(z,iv(t/151));tail=mul(nextz,iv(F(152,136)))
 return div((s[0],add(s,tail)[1]),(ep[0],add(ep,tail)[1]))
def boys(t,k):return boyspt(t[1],k)[0],boyspt(t[0],k)[1]
def cov(i,j):
 if i[0]!=j[0]:return (F(0),F(0))
 return (F(1),F(-1,2)) if i[1]==j[1] else (F(0),F(1,2))
def wick(v):
 if not v:return [F(1)]
 if len(v)%2:return [F(0)]
 r=[F(0)]*(len(v)//2+1)
 for i in range(1,len(v)):
  z=cov(v[0],v[i]);w=wick(v[1:i]+v[i+1:])
  for j,c in enumerate(w):
   for k,b in enumerate(z):r[j+k]+=c*b
 return r
def coeff(key):
 v=[(i,k//2) for k,i in enumerate(key) if i];return sum((c/F(2*j+1) for j,c in enumerate(wick(v))),F(0))
table={x:coeff(x) for x in itertools.product(range(4),repeat=4)}
def enc(rec):
 proof=rec['row']['proof'];r=rec['roster'];row=rec['row'];idx=rec['index'];label=['BFD-X','CCECP-X','STU-X'][idx]
 b=(P/(label+'-main.json')).read_bytes();c=(P/(label+'-main.dat')).read_bytes();assert b==rec['main'].encode()==rec['pin'].encode()==(P/(label+'-pin.json')).read_bytes();assert c==rec['ecp_main'].encode()==rec['ecp_pin'].encode()==(P/(label+'-pin.dat')).read_bytes();assert (sha(b),git(b),len(b))==(r['source_sha'],r['source_git'],r['source_bytes']) and (sha(c),git(c),len(c))==(r['coefficient_sha'],r['coefficient_git'],r['coefficient_bytes'])
 p=json.loads(b,parse_float=Decimal)['params'];assert p['N_up']==p['N_dn']==4 and (p.get('core_electrons')==2 if idx!=1 else 'core_electrons' not in p and p['variant']=='ccecp' and p['variant_note']=='ccECP on the second-row atoms (Na-Ar) only; first-row atoms and H all-electron')
 t=c.decode().split('\nECP\n')[1].split('\nEND')[0].strip();assert sha(t.encode())==r['section_sha'];channels={}
 for l in t.splitlines()[1:]:
  w=l.split()
  if w[0]=='X':k=w[1].lower();channels[k]=[]
  else:channels[k].append((int(w[0]),F(w[1]),F(w[2])))
 assert [(x['channel'],[(n,F(b),F(c)) for n,b,c in x['rows']]) for x in proof['channels']]==list(channels.items())
 assert proof['occupations']==[[s,i] for s in range(2) for i in range(4)] and proof['twice_S']==0 and proof['overlap']==[[str(int(i==j)) for j in range(4)] for i in range(4)]
 assert {tuple(k):F(v)/2 for k,v in proof['coulomb_coefficients']}==table
 pairs=[];paircoef=F(0)
 for i,j in itertools.combinations(range(8),2):
  x,y=i%4,j%4;J0=table[x,x,y,y];K=table[x,y,y,x];same=i//4==j//4;net=J0-K*same;paircoef+=net
  pairs.append(dict(i=i,j=j,direct=str(J0),exchange=str(K),same_spin=same,net=str(net)))
 assert pairs==proof['pairs'] and len(pairs)==28 and proof['same_spin_count']==12 and paircoef==F(proof['pair_coefficient'])
 scale=mul(iv(2),sqrt(div(iv(a),pi)));overlap(V(proof['internal_pair_scale']),scale);pe=mul(iv(paircoef),scale);overlap(V(proof['pair_interval']),pe)
 oe=[]
 for x,(s,o) in zip(proof['onebody'],proof['occupations']):
  l=int(o!=0);assert (x['spin'],x['orbital'],x['l'],F(x['kinetic']))==(s,o,l,a*(F(3,2)+l));nuc=mul(iv(-4),radial(l,1,F(0)));overlap(V(x['nuclear']),nuc);terms=[]
  assert [(w['channel'],w['n'],F(w['beta']),F(w['c'])) for w in x['terms']]==[(k,n,b,c) for k,ls in channels.items() for n,b,c in ls]
  for w in x['terms']:
   z=radial(l,w['n'],F(w['beta']));overlap(V(w['radial']),z);v=mul(iv(F(w['c'])),z);overlap(V(w['value']),v)
   selected=w['channel'] in ('ul','p' if l else 's');assert w['selected']==selected
   v=v if selected else iv(0);overlap(V(w['contribution']),v);terms.append(v)
  oe.append(summ([iv(F(x['kinetic'])),nuc]+terms))
 one=summ(oe);overlap(V(proof['onebody_interval']),one)
 coords=[]
 for x,y in zip(p['geometry'],proof['coordinate_hulls']):
  assert x['el']==y['el'];v=[]
  for raw,rec in zip(x['r'],y['components']):
   q=F(raw);f=F(float(q));assert F(rec['decimal'])==q and F(rec['binary64'])==f
   import struct
   assert int(rec['binary64_bits'],16)==int.from_bytes(struct.pack('>d',float(q)),'big')
   actual=V(rec['hull']);contains(actual,(min(q,f),max(q,f)));v.append(actual)
  coords.append(v)
 h=proof['heavy_index'];assert h==0
 moments={}
 for m in proof['hydrogen_moments']:
  i=m['H'];r=[sub(u,v) for u,v in zip(coords[i],coords[h])];t=mul(iv(gam),summ(sq(u) for u in r));overlap(V(m['t']),t);ff=[boys(t,k) for k in range(3)]
  for x,y in zip(m['F'],ff):overlap(V(x),y)
  for x,y in zip(m['r'],r):overlap(V(x),y)
  moments[i]=(r,ff)
 assert sorted(moments)==[1,2,3,4]
 hc=mul(iv(2),sqrt(div(iv(gam),pi)));he=[];assert [(x['H'],x['spin'],x['orbital']) for x in proof['hydrogen_attractions']]==[(h,s,o) for h in range(1,5) for s,o in proof['occupations']]
 for x in proof['hydrogen_attractions']:
  r,f=moments[x['H']];o=x['orbital'];v=f[0] if o==0 else add(sub(f[0],f[1]),mul(mul(iv(2*gam),sq(r[o-1])),f[2]));v=neg(mul(hc,v));overlap(V(x['contribution']),v);he.append(v)
 he=summ(he);overlap(V(proof['hydrogen_attraction_interval']),he)
 ne=[];assert [tuple(x['pair']) for x in proof['nuclear_pairs']]==list(itertools.combinations(range(5),2))
 for x in proof['nuclear_pairs']:
  i,j=x['pair'];z=[sub(u,v) for u,v in zip(coords[i],coords[j])];r2=summ(sq(u) for u in z);ch=[4 if k==0 else 1 for k in (i,j)];assert x['charges']==ch and r2[0]>0;overlap(V(x['r2']),r2)
  for w,v in zip(x['r'],z):overlap(V(w),v)
  q=div(iv(ch[0]*ch[1]),sqrt(r2));overlap(V(x['value']),q);ne.append(q)
 ne=summ(ne);overlap(V(proof['nuclear_interval']),ne)
 u=summ([one,pe,he,ne]);st=V(proof['U_total_interval']);overlap(st,u);assert st[1]-st[0]<=F(1,10**8) and V(proof['U_physical_interval'])==tuple(x/8 for x in st)
 tick=F(-(-st[1].numerator*10**10//st[1].denominator),10**10);assert F(row['upper_total'])==tick and F(row['upper_physical'])==tick/8 and tick>=u[0] and tick>=F(row['raw_lower'])
 print(label,'full256 ERI,28 pairs, all occupied central signed terms,15 coords,12 moments,32 H attractions,10 nuclear pairs, total overlap, storage PASS',flush=True)
g=J(P/'GENERIC.json');raw=J(P/'GENERIC-PILOT.json');assert g['controls']==[x['name'] for x in J(P/'CONTROLS.json')['controls']] and len(g['controls'])==83
assert H(P/'GENERIC-PILOT.json')==g['pilot_sha'] and (P/'GENERIC-PILOT.json').stat().st_size==g['pilot_bytes']
for v,j in zip(raw['records'],g['pilots']):assert len(C(v['row']))==j['bytes'];enc(v)
m=manifest(P/'GENERIC-FINAL.sha256',80);pre=manifest(P/'PRELOCK-GENERIC.sha256',71);assert set(pre)<=set(m) and all(m[k]==v for k,v in pre.items())
n=J(R/'GENERIC-NATIVE.json');x=J(X/'A-GENERIC-DIRECT-NATIVE.json');a=J(P/'AUTH-GENERIC.json');r=J(P/'GENERIC-root-receipt.json');d=J(R/'GENERIC-DISPOSITION.json')
assert H(X/'A-GENERIC-DIRECT-NATIVE.json')=='2c992022e98bc3d0018041be273eeddd18840f7979ada955a8e252cef4d23cb1' and n['native_exit']==x['exit_code']==0 and n['guard_stop']==x['guard_stop']==None and n['remaining_processes']==x['remaining_processes']==[]
assert d['final_sha']==H(P/'GENERIC-FINAL.sha256') and d['native_sha']==r['native_sha']==H(R/'GENERIC-NATIVE.json')
assert n['auth_sha']==H(P/'AUTH-GENERIC.json') and n['prelock_sha']==H(P/'PRELOCK-GENERIC.sha256') and r['result_sha']==H(P/'GENERIC.json')
for f in (P/'GENERIC-monitor.json',R/'GENERIC-MONITOR.jsonl'):assert H(f)==n['monitor_sha']
assert H(X/'A-GENERIC-MONITOR.jsonl')==x['monitor_sha'] and H(X/'A-GENERIC.stdout')==x['stdout_sha'] and H(X/'A-GENERIC.stderr')==x['stderr_sha']
for k in ('start_ns','hard_ns','start_mono_ns','hard_mono_ns','combined_start_ns','combined_hard_ns','combined_start_mono_ns','combined_hard_mono_ns'):assert a[k]==n[k]==r[k]==x['clock'][k]
assert n['hard_ns']-n['start_ns']==90*10**9 and n['combined_hard_ns']-n['combined_start_ns']==900*10**9 and n['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=x['observed_exit_epoch_ns']<n['hard_ns']
assert n['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=x['observed_exit_monotonic_ns']<n['hard_mono_ns']
assert 0<n['native_cpu_s']<90 and 0<x['native_cpu_s']<90 and n['samples']==n['proc_samples']>0 and x['samples']>0 and max(n['peak_AS'],n['peak_RSS'],n['aggregate_HWM'],x['peak_AS_bytes'],x['peak_RSS_bytes'],x['wait4_HWM_bytes']+x['root_parent_HWM_bytes'])<256*2**20 and max(n['peak_scratch'],x['peak_owned_bytes'])<28*2**20
q=2*(9*max(v['proof_ns'] for v in g['pilots'])+18*max(v['ingress_ns'] for v in g['pilots'])+9*max([v['writer_ns'] for v in g['pilots']]+[g['writer_proxy']['writer_ns']]))+15*10**9
assert q==g['qualification_ns']==r['qualification_ns']<180*10**9 and 0<g['elapsed_ns']<=r['elapsed_ns']<90*10**9
b=(P/'GENERIC-WRITER-PROXY.bin').read_bytes();assert len(b)==131072 and sha(b)==g['writer_proxy']['sha']=='2ee8a3723b2a1d285d45eb9b972da4a2f20709f87f2c1239f01d19def32a4e3b'
existing=sum((P/k).stat().st_size for k in set(pre)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin'})
assert g['projected_bytes']==existing+9*131072+262144<28*2**20
print('83 controls exact roster actual native0, all roles/native/outer clocks/caps, Q',q,'projection',g['projected_bytes'],'GFINAL',d['final_sha'],'PASS',flush=True)

# New exact fixture/source and control custody.
common=pathlib.Path('/tmp/Molecule9-common-manifest.sha256')
assert H(common)=='0024e6fe2a60f867f8f81e0069283df21144d12831bf14795fa19f8c1bef6a5d'
assert all(pre[k]==v for k,v in manifest(common,68).items())
assert H(P/'checker.py')=='f2e8be60afc7b58aa8725a490b1f2e7e5de03d39b5ac318e5271b247f73e8ed6'
armor=J(P/'FIXTURE-ARMOR.json')
assert len(raw['records'])==3 and len(g['pilots'])==3
for i,v in enumerate(raw['records']):
 t=armor['roster'][i];rr=v['roster'];assert all(rr[k]==t[k] for k in ('id','source_sha','source_git','source_bytes','coefficient_sha','coefficient_git','coefficient_bytes','source_style','section_sha','ordered_channels'))
 assert v['source_bytes']==t['source_bytes']>8192 and v['coefficient_bytes']==t['coefficient_bytes'] and len(C(v['row']))<=g['row_cap']==131072
 for q in json.loads(v['main'],parse_float=Decimal)['params']['geometry']:
  assert all(F(x)==0 or F(1,128)<=abs(F(x))<=4 for x in q['r'])
o=raw['open_spin_control'];r0=armor['open_spin_control'];assert o['roster']==r0 and o['main'].encode()==o['pin'].encode()==(P/'OPEN-SPIN-X-main.json').read_bytes()==(P/'OPEN-SPIN-X-pin.json').read_bytes()
b=o['main'].encode();assert len(b)==o['source_bytes']==r0['source_bytes']==8710 and sha(b)==r0['source_sha'] and git(b)==r0['source_git']
p=json.loads(b,parse_float=Decimal)['params'];assert (p['N_up'],p['N_dn'])==(2,1) and F(p['geometry'][0]['r'][0])==F(1,128)
occ=[(0,0),(0,1),(1,0)];assert o['occupation']==[list(x)for x in occ] and o['highest_weight'] is True and o['same_spin_pair_count']==1
ps=[]
for i,j in itertools.combinations(range(3),2):
 si,oi=occ[i];sj,oj=occ[j];is_same=si==sj;direct=2*table[oi,oi,oj,oj];exchange=2*table[oi,oj,oj,oi]*is_same
 ps.append(dict(key=[i,j],same_spin=is_same,direct_coefficient=str(direct),exchange_coefficient=str(exchange),net_coefficient=str(direct-exchange)))
assert ps==o['pairs']
counts={29:3,43:2,55:6,58:2,63:2,64:9,65:2,67:2,68:4,70:2,71:2,72:2,73:2,74:2,76:2,82:2}
cs=J(P/'CONTROLS.json')['controls'];assert len(raw['control_evidence'])==len(cs)==83
for i,(c,v) in enumerate(zip(cs,raw['control_evidence']),1):
 e=c['expected'];w=[]if e=='ACCEPT'else e.split('/')if '/'in e else [e]*counts.get(i,1)
 assert v==dict(name=c['name'],status='PASS',reasons=w),(i,v,w)
assert all(t['proof_ns']>0 and t['ingress_ns']>0 and t['writer_ns']>0 for t in g['pilots']) and g['writer_proxy']['writer_ns']>0
print('83 exact ordered reason records, raw fixture pin/QUEST, actual open-spin normalized direct/applied exchange, common68 and row cap PASS')
