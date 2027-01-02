from pathlib import Path
import json,hashlib,math,itertools,ast
from fractions import Fraction as F
S=Path('/tmp/Hchain20-LaneA-actual-20270102'); R=Path('/tmp/Hchain20-root-native-20270102/A'); E=Path('/tmp/Hchain20-parent-direct-20270102/A-GENERIC-DIRECT-NATIVE.json')
def H(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def J(p):return json.loads(p.read_bytes())
def canon(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def seal(path,roster):
 lines=path.read_text().splitlines();d={x.split('  ',1)[1]:x.split('  ',1)[0] for x in lines}
 assert len(lines)==len(d)==roster and all(H(S/k)==v for k,v in d.items())
 assert path.read_text()==''.join(d[k]+'  '+k+'\n' for k in sorted(d))
 return d
m=seal(S/'GENERIC-FINAL.sha256',72); st=seal(S/'PRELOCK-GENERIC.sha256',64)
assert H(S/'checker.py')=='46dac818d4d2d9b8bba893df35f5017de671b5d2090a1ef76912ad1af1d77087'
assert {p.name for p in S.iterdir()}==set(m)|{'GENERIC-FINAL.sha256'}
common={x.split('  ',1)[1]:x.split('  ',1)[0] for x in Path('/tmp/Hchain20-common-manifest.sha256').read_text().splitlines()}
assert len(common)==61 and all(st[k]==v for k,v in common.items())
g=J(S/'GENERIC.json'); rec=J(S/'GENERIC-root-receipt.json'); n=J(R/'GENERIC-NATIVE.json'); a=J(S/'AUTH-GENERIC.json'); outer=J(E)
assert H(E)=='fe464c6ece60af011a98522427bc7b83e978a1d94f0567903073fa834866bec9'
assert outer['status']==n['status']==rec['status']==g['status']=='PASS'
assert type(outer['exit_code'])is type(n['native_exit'])is type(rec['exit_code'])is int and outer['exit_code']==n['native_exit']==rec['exit_code']==0
assert outer['guard_stop'] is n['guard_stop'] is rec['guard_stop'] is None and outer['remaining_processes']==n['remaining_processes']==[]
assert n['monitor_sha']==H(R/'GENERIC-MONITOR.jsonl')==H(S/'GENERIC-monitor.json') and rec['native_sha']==H(R/'GENERIC-NATIVE.json')
assert J(R/'GENERIC-DISPOSITION.json')==dict(status='PASS',final_sha=H(S/'GENERIC-FINAL.sha256'),native_sha=rec['native_sha'])
assert H(R/'GENERIC-DISPOSITION.json')==outer['disposition_sha']==J(R/'GENERIC-ACTOR-OBSERVED.json')['disposition_sha']
assert rec['result_sha']==H(S/'GENERIC.json') and rec['authorization_sha']==H(S/'AUTH-GENERIC.json')==n['auth_sha'] and rec['prelock_sha']==H(S/'PRELOCK-GENERIC.sha256')==n['prelock_sha']
for x in ['start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns']:
 assert a[x]==n[x]==rec[x]==outer['clock'][x]
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9 and a['combined_hard_ns']-a['combined_start_ns']==a['combined_hard_mono_ns']-a['combined_start_mono_ns']==1200*10**9
assert a['start_ns']<n['launch_epoch_ns']<n['observed_exit_epoch_ns']<outer['observed_exit_epoch_ns']<a['hard_ns']
assert a['start_mono_ns']<n['launch_mono_ns']<n['observed_exit_monotonic_ns']<outer['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert n['peak_AS']<128*2**20 and n['aggregate_HWM']<128*2**20 and n['peak_RSS']<128*2**20 and outer['peak_AS_bytes']<128*2**20 and outer['peak_RSS_bytes']<128*2**20 and outer['peak_owned_bytes']<14*2**20
assert n['samples']==n['proc_samples']==len((R/'GENERIC-MONITOR.jsonl').read_text().splitlines()) and n['samples']>0 and outer['samples']>0
inner=[json.loads(x)for x in (R/'GENERIC-MONITOR.jsonl').read_text().splitlines()]
om=E.parent/'A-GENERIC-MONITOR.jsonl';outerrows=[json.loads(x)for x in om.read_text().splitlines()]
assert H(om)==outer['monitor_sha'] and len(outerrows)==outer['samples']
for x in inner:
 assert x['AS']==sum(p[3]for p in x['processes']) and x['RSS']==sum(p[4]for p in x['processes']) and x['AS']<128*2**20 and x['RSS']<128*2**20
for x in outerrows:
 assert x['as_bytes']==sum(p[2]for p in x['tree']) and x['rss_bytes']==sum(p[3]for p in x['tree']) and x['as_bytes']<128*2**20 and x['rss_bytes']<128*2**20 and x['owned_bytes']<14*2**20
assert max(x['AS']for x in inner)==n['peak_AS'] and max(x['RSS']for x in inner)==n['peak_RSS']
assert max(x['as_bytes']for x in outerrows)==outer['peak_AS_bytes'] and max(x['rss_bytes']for x in outerrows)==outer['peak_RSS_bytes']
assert all(a['mono_ns']<=b['mono_ns'] for a,b in zip(inner,inner[1:])) and all(a['mono_ns']<=b['mono_ns'] for a,b in zip(outerrows,outerrows[1:]))
assert H(E.parent/'A-GENERIC.stdout')==outer['stdout_sha'] and H(E.parent/'A-GENERIC.stderr')==outer['stderr_sha']
assert n['native_cpu_s']<120 and outer['native_cpu_s']<120
p=g['pilots'];rowmax=max(x['bytes']for x in p);q=2*(20*max(x['proof_ns']for x in p)+40*max(x['ingress_ns']for x in p)+20*max(x['writer_ns']for x in p))+10*10**9
assert q==g['qualification_ns']==rec['qualification_ns']<240*10**9 and 0<g['elapsed_ns']<rec['elapsed_ns']<120*10**9
entry={'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr'}
assert sum((S/k).stat().st_size for k in set(st)|entry|{'GENERIC-PILOT.json'})+20*rowmax+65536==g['projected_bytes']<14*2**20
assert g['pilot_sha']==H(S/'GENERIC-PILOT.json') and g['pilot_bytes']==(S/'GENERIC-PILOT.json').stat().st_size
print('native and custody PASS',q,g['projected_bytes'],flush=True)
# Independent integer endpoint implementation for frozen raw proof, with a separate
# higher precision alternate scalar computation (different pi/exp/Boys series).
D=2**256; W=2**640
def calc(D):
 def I(x):
  x=F(x)*D;return x.numerator//x.denominator,-(-x.numerator//x.denominator)
 def A(a,b):return a[0]+b[0],a[1]+b[1]
 def M(a,b):
  q=[a[i]*b[j]for i in range(2)for j in range(2)]
  return min(q)//D,-(-max(q)//D)
 def Sc(a,q):
  q=F(q);v=sorted(F(x)*q for x in a);return v[0].numerator//v[0].denominator,-(-v[1].numerator//v[1].denominator)
 def Inv(a):
  assert a[0]*a[1]>0
  l,h=F(D*D,a[1]),F(D*D,a[0]);return l.numerator//l.denominator,-(-h.numerator//h.denominator)
 def Sq(a):
  l,h=a;return math.isqrt(l*D),math.isqrt(h*D)+int(math.isqrt(h*D)**2!=h*D)
 def Sum(xs):
  l=h=0
  for a,b in xs:l+=a;h+=b
  return l,h
 return I,A,M,Sc,Inv,Sq,Sum
I,A,M,Sc,Inv,Sq,Sum=calc(D)
Iw,Aw,Mw,Sw,Vw,Rw,Uw=calc(W)
def altpi():
 a=[]
 for n in (2,3):
  t=Uw(Iw(F((-1)**k,(2*k+1)*n**(2*k+1)))for k in range(384))
  a.append((t[0],t[1]+Iw(F(1,769*n**769))[1]))
 return Sw(Aw(*a),4)
piW=altpi()
def alt_exp(x):
 k=0;x=F(x)
 while x>F(1,2): k+=1;x/=2
 t=Iw(1);s=t
 for j in range(1,192):t=Sw(t,-x/j);s=Aw(s,t)
 nxt=Sw(t,-x/192);s=(max(0,s[0]),min(W,s[1]+nxt[1]))
 for _ in range(k):s=Mw(s,s);s=(max(0,s[0]),min(W,s[1]))
 return s
def alt_boys(x):
 x=F(x)
 if x==0:return W,W
 if x>96:
  u=Sw(Mw(Rw(piW),Vw(Rw(Iw(x)))),F(1,2))
  t=Sw(alt_exp(x),1/(2*x));return max(0,u[0]-t[1]),u[1]
 t=Iw(1);s=t
 for j in range(1,768):
  t=Sw(t,-x*F(2*j-1,j*(2*j+1)));s=Aw(s,t)
 t=Sw(t,-x*F(1535,768*1537))
 return max(0,s[0]),min(W,s[1]+t[1])
def rt(v):
 q=tuple(F(x)*D for x in v);assert all(x.denominator==1 for x in q);return tuple(int(x)for x in q)
def mt(v):return [[tuple(map(int,x))for x in row]for row in v]
def ol(a,b):return max(F(a[0],D),F(b[0],W))<=min(F(a[1],D),F(b[1],W))
def gettab(v,count):
 assert [x[0]for x in v]==list(range(count));return [rt(x[1])for x in v]
def inv_mid(MM,B):
 n=len(MM);z=[[F(MM[i][j],D)for j in range(n)]+[F(int(i==j))for j in range(n)]for i in range(n)]
 piv=[]
 for k in range(n):
  x=z[k][k];assert x>0;piv.append(x);z[k]=[v/x for v in z[k]]
  for i in range(n):
   if i==k:continue
   x=z[i][k];z[i]=[a-x*b for a,b in zip(z[i],z[k])]
 assert all(B[i][j]==math.floor(z[i][j+n]*D)for i in range(n)for j in range(n))
 return piv
def exact_proof(row):
 v=row['proof'];N=row['N'];R=F(row['R']);al=F(row['alpha']); p=rt(v['pi']);assert ol(p,piW)
 S0=gettab(v['overlap_table'],N);ba=gettab(v['boys_attraction'],2*N-1);be=gettab(v['boys_eri'],2*N-1)
 for d,x in enumerate(S0):assert ol(x,alt_exp(al*(d*R)**2/2))
 for d,x in enumerate(ba):assert ol(x,alt_boys(al*(d*R)**2/2))
 for d,x in enumerate(be):assert ol(x,alt_boys(al*(d*R)**2/4))
 print('scalar tables PASS',R,flush=True)
 A0=[(0,0)]*(2*N-1);X0=[(0,0)]*(2*N-1);Ac=[0]*(2*N-1);Xc=[0]*(2*N-1);ke=(0,0)
 for spin,b in enumerate(v['spin_blocks']):
  sites=list(range(spin,N,2)); assert b['spin']==spin and b['sites']==sites and int(b['matrix_tick_denominator'])==D
  n=len(sites);S=mt(b['S']);P=mt(b['P']);T=mt(b['T']);B=[list(map(int,r))for r in b['B']];mid=[list(map(int,r))for r in b['midpoint']]
  assert S==[[S0[abs(i-j)]for j in sites]for i in sites] and mid==[[(x+y)//2 for x,y in r]for r in S]
  assert list(map(F,b['pivots']))==inv_mid(mid,B)
  E0=[[A(I(int(i==j)),Sc(Sum(M((B[i][k],B[i][k]),S[k][j])for k in range(n)),-1))for j in range(n)]for i in range(n)]
  assert mt(b['residual'])==E0
  r=F(max(sum(max(abs(x),abs(y))for x,y in a)for a in E0),D);bn=F(max(sum(abs(x)for x in a)for a in B),D);eta=I(r*bn/(1-r))[1]
  assert r==F(b['r'])<F(1,2) and bn==F(b['bnorm']) and F(eta,D)==F(b['eta']) and P==[[(x-eta,x+eta)for x in z]for z in B]
  for u,i in enumerate(sites):
   for w,j in enumerate(sites):
    t=Sc(S[u][w],3*al/2-al*al*((i-j)*R)**2/2)
    assert T[u][w]==t;ke=A(ke,M(P[u][w],T[u][w]))
    m=i+j;A0[m]=A(A0[m],M(P[u][w],S[u][w]));Ac[m]+=1
  # independent midpoint pair partition (i,l),(k,j), complete ordered quadruples
  ctr={}
  for i,l in itertools.product(range(n),repeat=2):ctr.setdefault(sites[i]+sites[l],[]).append((i,l))
  for m,ps in ctr.items():
   for o,qs in ctr.items():
    d=abs(m-o)
    for i,l in ps:
     for k,j in qs:
      z=M(M(P[i][j],P[k][l]),M(S[i][l],S[k][j]))
      X0[d]=A(X0[d],z);Xc[d]+=1
  print('inverse/group block PASS',spin,flush=True)
 assert sum(Ac)==2*(N//2)**2 and sum(Xc)==2*(N//2)**4
 assert [[x[0],rt(x[1]),x[2]]for x in v['A_m']]==[[i,A0[i],Ac[i]]for i in range(2*N-1)]
 assert [[x[0],rt(x[1]),x[2]]for x in v['X_d']]==[[i,X0[i],Xc[i]]for i in range(2*N-1)]
 j0=Sc(Sq(M(I(al),Inv(p))),2);v0=Sc(Sq(M(I(2*al),Inv(p))),-2)
 att=M(v0,Sum(M(x,ba[abs(m-2*j)])for m,x in enumerate(A0)for j in range(N)))
 dr=Sc(M(j0,Sum(M(M(x,y),be[abs(m-n)])for m,x in enumerate(A0)for n,y in enumerate(A0))),F(1,2))
 xc=Sc(M(j0,Sum(M(x,be[i])for i,x in enumerate(X0))),F(-1,2))
 assert v['nuclear_shells']==[[d,N-d]for d in range(1,N)]
 nu=I(sum(F(N-d,d)/R for d in range(1,N)))
 comp=[ke,att,dr,xc,nu]
 assert [rt(v[k+'_interval'])for k in ('kinetic','attraction','direct','exchange','nuclear')]==comp
 total=Sum(comp);assert rt(v['U_total_interval'])==total and list(map(F,v['U_physical_interval']))==[F(x,D*N)for x in total]
 up=F(math.ceil(F(total[1],D)*10**10),10**10)
 assert F(total[1]-total[0],D)<=F(1,10**8) and F(row['raw_lower'])==N*F(row['active_lower'])<=F(total[1],D) and up==F(row['upper_total'])==N*F(row['upper_physical'])
 assert row['status']=='PASS' and row['negative']==(up<0) and row['lower_sanity'] is True
 print('signed full row PASS',row['id'],flush=True)
raw=J(S/'GENERIC-PILOT.json');assert len(raw['records'])==2
for i,x in enumerate(raw['records']):
 lab='GRAM-SYNTH-'+('X','Y')[i]
 assert x['main']==x['pin']==(S/(lab+'-main.json')).read_text()==(S/(lab+'-pin.json')).read_text()
 assert len(x['main'].encode())==x['source_bytes'] and x['roster']['source_sha']==H(S/(lab+'-main.json')) and len(canon(x['row']))==g['pilots'][i]['bytes']
 assert x['row']['N']==32 and x['row']['R']==['19/20','37/20'][i] and x['row']['alpha']==['2/5','9/10'][i]
 exact_proof(x['row'])
ca=raw['records'][0]['row']['proof']['generic_controls']
assert len(ca)==48 and [c['name'] for c in ca]==g['controls'] and all(c['status']=='PASS' for c in ca)
neg={1:'source twin',2:'source digest',3:'source bytes',4:'source model',5:'source boundary',6:'source basis',7:'source spin',8:'source R',9:'source fields',11:'fixed alpha',12:'literal uncontracted S',13:'synthetic alpha scope',16:'interval denominator',28:'inverse residual',29:'Gram dimensions',30:'LDL positive pivot',31:'inverse radius',34:'ERI prefactor',36:'cross-spin exchange',37:'group row census',38:'group counts',40:'one electron self',41:'nuclear census',42:'storage factor',43:'lower consistency'}
assert all(ca[i]['detail']==v for i,v in neg.items())
assert ca[32]['detail'][2]=='attraction square identity' and ca[45]['detail']==['clock','clock'] and ca[46]['detail']==['resources','resources','inherited limits','inherited limits','capacity','scratch cap'] and ca[47]['detail']==['auth scope','entry roles','auth scope']
def fr(v):return tuple(map(F,v))
d=[c['detail']for c in ca]
assert ol(rt(d[14]),piW) and F(314159,100000)<fr(d[14])[0]<=fr(d[14])[1]<F(314160,100000)
l,h=fr(d[15]);assert l*l<=2<=h*h
assert ol(rt(d[18]),alt_exp(F(1,7))) and ol(rt(d[19]),alt_exp(F(4096)))
assert ol(rt(d[20][0]),alt_exp(F(1,2))) and max(fr(d[20][0])[0],fr(d[20][1])[0])<=min(fr(d[20][0])[1],fr(d[20][1])[1])
assert ol(rt(d[22]),alt_boys(F(1,7)))
xs=[F(1535,16),F(96),F(1537,16)]
for x,y in zip(xs,d[23]):assert ol(rt(y),alt_boys(x)) and fr(d[24])[0]<=fr(y)[0]<=fr(y)[1]<=fr(d[24])[1]
assert fr(d[23][0])[0]>fr(d[23][1])[1] and fr(d[23][1])[0]>fr(d[23][2])[1]
assert ol(rt(d[25]),alt_boys(F(4096)))
for q in [26,27]:
 b=d[q];MM=[list(map(int,r))for r in b['midpoint']];B=[list(map(int,r))for r in b['B']]
 assert inv_mid(MM,B)==list(map(F,b['pivots']))
 P0=mt(b['P']); ex0=[[F(1),F(0)],[F(0),F(1)]] if q==26 else [[F(9,8),-F(3,8)],[-F(3,8),F(9,8)]]
 assert all(F(P0[i][j][0],D)<=ex0[i][j]<=F(P0[i][j][1],D)for i in range(2)for j in range(2))
assert fr(d[32][0])==(F(3,32),F(3,32))
a0,a1=fr(d[32][1]);assert a0<=a1<0 and a1*a1<=F(1,2)/F(piW[1],W) and F(1,2)/F(piW[0],W)<=a0*a0
a0,a1=fr(d[33][0]);assert a0>0 and a0*a0<=F(1,4)/F(piW[1],W) and F(1,4)/F(piW[0],W)<=a1*a1
assert [fr(x)for x in d[35]]==[(F(2),F(2)),(-F(1),-F(1))] and fr(d[39])==(-F(6),-F(3))
print('all48 controls exact observed and proof/cap/clock PASS')
