
import json,hashlib,pathlib,math,re
from fractions import Fraction as F
from decimal import Decimal
S=pathlib.Path('/tmp/Hchain20-LaneB-actual-20270102');R=pathlib.Path('/tmp/Hchain20-root-native-20270102/B');O=pathlib.Path('/tmp/Hchain20-parent-direct-20270102')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def J(p):return json.loads(p.read_bytes())
def norm(p):return hashlib.sha1(b'blob '+str(len(p.read_bytes())).encode()+b'\0'+p.read_bytes()).hexdigest()
def enc(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def hh(b):return hashlib.sha256(b).hexdigest()
g=J(S/'GENERIC.json');raw=J(S/'GENERIC-PILOT.json');a=J(S/'AUTH-GENERIC.json');n=J(R/'GENERIC-NATIVE.json');o=J(O/'B-GENERIC-DIRECT-NATIVE.json')
m={k:h for h,k in (l.split('  ') for l in (S/'PRELOCK-GENERIC.sha256').read_text().splitlines())};assert len(m)==64 and all(sha(S/k)==h for k,h in m.items())
assert sha(S/'PRELOCK-GENERIC.sha256')==a['prelock_sha']==n['prelock_sha'] and sha(S/'AUTH-GENERIC.json')==n['auth_sha']
assert a['checker_sha']==sha(S/'checker.py') and a['ownership_sha']==sha(S/'OWNERSHIP.json') and a['review_sha']==sha(S/'SOURCE-REVIEW.md')
assert g['pilot_sha']==sha(S/'GENERIC-PILOT.json') and g['pilot_bytes']==(S/'GENERIC-PILOT.json').stat().st_size
assert sha(S/'GENERIC.stderr')==n['stderr_sha'] and sha(S/'GENERIC.stdout')==n['stdout_sha'];assert n['native_exit']==1 and n['guard_stop']=='NATIVE' and o['exit_code']==1 and o['guard_stop'] is None and not n['remaining_processes'] and not o['remaining_processes']
assert sha(R/'GENERIC-MONITOR.jsonl')==n['monitor_sha'] and sha(O/'B-GENERIC-MONITOR.jsonl')==o['monitor_sha'] and sha(O/'B-GENERIC.stderr')==o['stderr_sha']
assert all(n[k]==a[k] for k in ['start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns'])
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9 and a['combined_hard_ns']-a['combined_start_ns']==a['combined_hard_mono_ns']-a['combined_start_mono_ns']==1200*10**9
assert a['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert n['observed_exit_epoch_ns']<=o['observed_exit_epoch_ns']<a['combined_hard_ns'] and n['observed_exit_monotonic_ns']<=o['observed_exit_monotonic_ns']<a['combined_hard_mono_ns']
assert n['peak_RSS']<128*2**20 and n['peak_AS']<128*2**20 and o['peak_RSS_bytes']<128*2**20 and o['peak_AS_bytes']<128*2**20
p=g['pilots'];q=40*max(x['proof_ns'] for x in p)+80*max(x['ingress_ns'] for x in p)+40*max(x['writer_ns'] for x in p)+10**10;assert q==g['qualification_ns']>=240*10**9 and g['status']=='NONADMISSION'
assert g['projected_bytes']==sum((S/k).stat().st_size for k in set(m)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC-PILOT.json'})-(S/'GENERIC.stderr').stat().st_size+20*max(x['bytes']for x in p)+65536
assert not list(S.glob('ROW-*')) and not (S/'TARGET.json').exists() and not (S/'AUTH-TARGET.json').exists()
print('custody native',sha(R/'GENERIC-NATIVE.json'),sha(O/'B-GENERIC-DIRECT-NATIVE.json'),'Q',q,'projection',g['projected_bytes'],'roles',len(m),len(list(S.iterdir())))
D=1<<256
def f(t):return F(t)
def ticks(x):return tuple(int(F(t)*D) for t in x)
def T(x):return tuple(map(int,x))
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[1],-x[0]
def mul(x,y):
 z=[a*b for a in x for b in y];return min(z)//D,-(-max(z)//D)
def sc(x,y):
 v=sorted(F(a)*y for a in x);return v[0].numerator//v[0].denominator,-(-v[1].numerator//v[1].denominator)
def suma(xs):
 a=b=0
 for x,y in xs:a+=x;b+=y
 return a,b
def overlaps(a,b):return max(a[0],b[0])<=min(a[1],b[1])
def inside(a,b):return a[0]<=b[0]<=b[1]<=a[1]
def matrix(x):return [[T(v)for v in r]for r in x]
for i,record in enumerate(raw['records']):
 r=record['row'];z=r['proof'];alpha=F(r['alpha']);Rr=F(r['R']);N=r['N'];assert N==32
 assert record['main'].encode()==(S/f'GRAM-SYNTH-{"XY"[i]}-main.json').read_bytes()==record['pin'].encode() and len(enc(r))==p[i]['bytes']
 assert r['source_sha']==hh(record['main'].encode()) and r['source_git']==norm(S/f'GRAM-SYNTH-{"XY"[i]}-main.json')
 assert len(z['spin_blocks'])==2 and z['exchange_count']==2*16**4 and z['hartree_pair_count']==63**2
 # Reconstruct exact certificates from actual stored interval tables, independent order of contractions.
 Otab=[ticks(v)for j,v in z['overlap_table']];F0a=[ticks(v)for j,v in z['boys_attraction']];F0e=[ticks(v)for j,v in z['boys_eri']]
 C=ticks(z['attraction_prefactor']);J0=ticks(z['J0']);A=[(0,0)]*63;X=[(0,0)]*63;ac=[0]*63;xc=[0]*63;K=[];V=[]
 for spin,b in enumerate(z['spin_blocks']):
  sites=list(range(spin,N,2));assert b['sites']==sites;M=matrix(b['S']);E=matrix(b['residual']);P=matrix(b['P']);B=[[int(v)for v in row]for row in b['B']];Tmat=matrix(b['T'])
  assert all(M[u][v]==Otab[abs(sites[u]-sites[v])]for u in range(16)for v in range(16))
  E2=[[(D if u==v else 0)-suma(mul((B[u][k],B[u][k]),M[k][v]) for k in range(16))[1] for v in range(16)]for u in range(16)]
  for u in range(16):
   for v in range(16):
    t=suma(mul((B[u][k],B[u][k]),M[k][v])for k in range(16));assert E[u][v]==((D if u==v else 0)-t[1],(D if u==v else 0)-t[0])
  rn=max(sum(max(abs(a),abs(b))for a,b in row)for row in E);bn=max(sum(map(abs,row))for row in B);eta=F(rn*bn,D*(D-rn));et=(eta*D).__ceil__()
  assert F(b['r'])==F(rn,D)<F(1,2) and F(b['bnorm'])==F(bn,D) and F(b['eta'])==F(et,D)
  assert all(P[u][v]==(B[u][v]-et,B[u][v]+et)for u in range(16)for v in range(16))
  for u in range(16):
   for v in range(16):
    d=abs(sites[u]-sites[v]);m=sites[u]+sites[v];t=sc(M[u][v],F(3,2)*alpha-alpha**2*Rr**2*d*d/2);assert Tmat[u][v]==t
    K.append(mul(P[u][v],t))
    V.append(mul(P[u][v],neg(mul(mul(C,M[u][v]),suma(F0a[abs(m-2*k)]for k in range(N))))))
    A[m]=add(A[m],mul(P[u][v],M[u][v]));ac[m]+=1
  # Enumerate Cartesian ordered 4-tuples, rather than production centre groups.
  for u in range(16):
   for v in range(16):
    for k in range(16):
     for l in range(16):
      d=abs(sites[u]+sites[l]-sites[k]-sites[v])
      t=mul(mul(P[u][v],P[k][l]),mul(M[u][l],M[k][v]));X[d]=add(X[d],t);xc[d]+=1
 assert all([j,ticks(v),c]==[j,A[j],ac[j]]for j,v,c in z['A_m']) and all([j,ticks(v),c]==[j,X[j],xc[j]]for j,v,c in z['X_d'])
 direct=sc(mul(J0,suma(mul(mul(A[m],A[n]),F0e[abs(m-n)])for m in range(63)for n in range(63))),F(1,2));exchange=sc(mul(J0,suma(mul(X[d],F0e[d])for d in range(63))),F(-1,2));nu=sum(F(N-d,d)/Rr for d in range(1,N))
 assert [(d,N-d,str(d*Rr))for d in range(1,N)]==[tuple(x)for x in z['nuclear_shells']]
 for k,t in [('kinetic_interval',suma(K)),('attraction_interval',suma(V)),('direct_interval',direct),('exchange_interval',exchange)]:assert ticks(z[k])==t
 U=suma([suma(K),suma(V),direct,exchange,(math.floor(nu*D),math.ceil(nu*D))]);assert ticks(z['U_total_interval'])==U
 assert [F(t)for t in z['U_physical_interval']]==[F(x,D*N)for x in U]
 assert F(r['upper_total'])==F(math.ceil(F(U[1],D)*10**10),10**10) and F(r['upper_physical'])==F(r['upper_total'])/N and F(U[1]-U[0],D)<=F(1,10**8) and F(r['raw_lower'])<=F(U[1],D)
 print('pilot',i,'all ordered',sum(ac),sum(xc),'residual/group/contraction PASS', 'width',str(F(U[1]-U[0],D)))
ctrl=raw['records'][0]['row']['proof']['generic_control_records'];assert [x['name']for x in ctrl]==g['controls'] and len(ctrl)==48 and all(x['subchecks'] and all(y['status']in ('ACCEPT','REJECT')and y['reason'] for y in x['subchecks'])for x in ctrl)
print('48 controls',sum(len(x['subchecks'])for x in ctrl),'subchecks; no target/retry')
