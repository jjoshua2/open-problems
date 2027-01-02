import json, hashlib, math, itertools, pathlib, functools
from fractions import Fraction as F
from decimal import Decimal
P=pathlib.Path('/tmp/eCEPP28-production-recovery-LaneA-actual-20270102'); R=pathlib.Path('/tmp/eCEPP28-production-recovery-root-native-20270102/A'); X=pathlib.Path('/tmp/eCEPP28-production-recovery-parent-direct-20270102')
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
 idx=rec['index'];el=('X','Y')[idx];row=rec['nocpp_row'];proof=row['proof'];cpp=rec['cpp_row'];cp=cpp['proof'];fac=row['factor'];N=row['N'];Q=row['Q'];nh=row['nH'];up=row['N_up'];dn=row['N_dn']
 packet={}
 for k,n,ext in [('nocpp','noCPP','json'),('cpp','CPP','json'),('pp','PP','dat'),('casino','CPP-CASINO','dat'),('molpro','CPP-MOLPRO','dat'),('author','AUTHOR','txt')]:
  b=rec[k+'_main'].encode();assert b==rec[k+'_pin'].encode()==(P/f'FIXTURE-{el}-{n}-main.{ext}').read_bytes()==(P/f'FIXTURE-{el}-{n}-pin.{ext}').read_bytes()
  packet[k]={'bytes':len(b),'git':git(b),'sha':sha(b)}
  if k in ('nocpp','cpp'):
   r=row if k=='nocpp' else cpp;assert (r['source_git'],r['source_sha'])==(git(b),sha(b))
 p0=json.loads(rec['nocpp_main'],parse_float=Decimal);p1=json.loads(rec['cpp_main'],parse_float=Decimal);p=p0['params'];assert p['charge']==0 and p['basis']=='none' and p['core_electrons']==row['core']==2 and p['N_up']==up and p['N_dn']==dn and p0['n_electrons']==N==up+dn and N==Q+nh and row['heavy_Z']==Q+2 and fac==(1 if row['model']=='Atom' else N)
 def same(o):return {**{k:v for k,v in o.items() if k not in ('rows','instance_id','params')},'params':{k:v for k,v in o['params'].items()if k!='variant'}}
 meta=same(p0);assert meta==same(p1)
 if row['model']=='Atom':geo=[{'el':el,'r':[0,0,0]}];assert p['element']==el and p['Z']==row['heavy_Z']
 else:
  geo=p['geometry'];meta['params']['geometry']=row['geometry_tokens']
 assert len(geo)==nh+1 and geo[0]['el']==el and all(x['el']=='H'for x in geo[1:]) and row['id']==p0['instance_id'] and cpp['id']==p1['instance_id'] and p['variant']==row['variant'] and p1['params']['variant']==cpp['variant']
 assert sha(C(meta))==proof['pair_metadata_sha']==cp['pair_metadata_sha']
 ep={k:v for k,v in packet.items()if k not in ('nocpp','cpp')};assert proof['parameter_packet']==cp['parameter_packet']==ep
 t=rec['pp_main'].splitlines();assert t[0].strip()==f'ECP,{el},2,2,0' and len(t)==22
 channels={}
 for i,tag in enumerate(('Vd','Vs-Vd','Vp-Vd')):
  assert t[1+7*i].strip().split('!')[-1]==tag
  channels[tag]=[(int(n),F(b),F(c))for n,b,c in (line.rstrip().rstrip(';').split(',')for line in t[2+7*i:8+7*i])]
 assert all(len(v)==6 and all(b>0 for n,b,c in v)for v in channels.values()) and [n for n,b,c in channels['Vd']]==[1,2,2,2,2,3] and sum(c for n,b,c in channels['Vd']if n==1)==Q
 assert [(x['channel'],[(n,F(b),F(c)) for n,b,c in x['rows']]) for x in proof['channels']]==list(channels.items()) and proof['local_d_common']
 occ=[[s,i]for s,k in enumerate((up,dn))for i in range(k)]
 assert F(proof['a'])==a and proof['occupations']==occ and proof['twice_S']==up-dn and proof['overlap']==[[str(int(i==j)) for j in range(4)] for i in range(4)]
 assert {tuple(k):F(v)/2 for k,v in proof['coulomb_coefficients']}==table
 pairs=[];paircoef=F(0)
 for i,j in itertools.combinations(range(N),2):
  s,x=occ[i];u,y=occ[j];J0=table[x,x,y,y];K=table[x,y,y,x];same=s==u;net=J0-K*same;paircoef+=net
  pairs.append(dict(i=i,j=j,direct=str(J0),exchange=str(K),same_spin=same,net=str(net)))
 assert pairs==proof['pairs'] and len(pairs)==proof['pair_count']==N*(N-1)//2 and proof['same_spin_count']==sum(x['same_spin']for x in pairs) and paircoef==F(proof['pair_coefficient'])
 scale=mul(iv(2),sqrt(div(iv(a),pi)));overlap(V(proof['internal_pair_scale']),scale);overlap(V(proof['coulomb_coefficient_scale']),div(scale,iv(2)));pe=mul(iv(paircoef),scale);overlap(V(proof['pair_interval']),pe)
 oe=[];oe_report=[];assert len(proof['onebody'])==N and proof['onebody_term_tick_bits']==192
 tick=lambda w:tuple(F(z,2**192)for z in w)
 for x,(s,o) in zip(proof['onebody'],occ):
  l=int(o!=0);assert (x['spin'],x['orbital'],x['l'],F(x['kinetic']))==(s,o,l,a*(F(3,2)+l));nuc=mul(iv(-Q),radial(l,1,F(0)));overlap(V(x['nuclear']),nuc);terms=[]
  assert [(w['channel'],w['n'],F(w['beta']),F(w['c'])) for w in x['terms']]==[(k,n,b,c) for k,ls in channels.items() for n,b,c in ls]
  for w in x['terms']:
   z=radial(l,w['n'],F(w['beta']));contains(tick(w['radial_ticks']),z);v=mul(iv(F(w['c'])),z);contains(tick(w['value_ticks']),v)
   selected=w['channel'] in ('Vd','Vp-Vd' if l else 'Vs-Vd');assert w['selected']==selected
   v=v if selected else iv(0);contains(tick(w['contribution_ticks']),v);terms.append(v)
  oe.append(summ([iv(F(x['kinetic'])),nuc]+terms));oe_report.extend([V(x['nuclear']),(F(x['kinetic']),F(x['kinetic']))]+[tick(w['contribution_ticks'])for w in x['terms']])
 one=summ(oe);contains(V(proof['onebody_interval']),one);assert V(proof['onebody_interval'])==tuple(sum(w[k]for w in oe_report)for k in range(2))
 coords=[]
 assert len(geo)==len(proof['coordinate_hulls'])==len(row['geometry_tokens'])
 for x,y,rt in zip(geo,proof['coordinate_hulls'],row['geometry_tokens']):
  assert x['el']==y['el']==rt['el'];v=[]
  for raw,rr,token in zip(x['r'],y['components'],rt['r']):
   q=F(raw);f=F(float(q));assert F(rr['decimal'])==q==F(token) and F(rr['binary64'])==f
   import struct
   assert int(rr['binary64_bits'],16)==int.from_bytes(struct.pack('>d',float(q)),'big')
   actual=V(rr['hull']);contains(actual,(min(q,f),max(q,f)));v.append(actual)
  coords.append(v)
 h=proof['heavy_index'];assert h==0
 moments={}
 for m in proof['hydrogen_moments']:
  i=m['H'];r=[sub(u,v) for u,v in zip(coords[i],coords[h])];t=mul(iv(gam),summ(sq(u) for u in r));overlap(V(m['t']),t);ff=[boys(t,k) for k in range(3)]
  for x,y in zip(m['F'],ff):overlap(V(x),y)
  for x,y in zip(m['r'],r):overlap(V(x),y)
  moments[i]=(r,ff)
 assert sorted(moments)==list(range(1,nh+1))
 hc=mul(iv(2),sqrt(div(iv(gam),pi)));he=[];assert [(x['H'],x['spin'],x['orbital']) for x in proof['hydrogen_attractions']]==[(h,s,o) for h in range(1,nh+1) for s,o in occ]
 for x in proof['hydrogen_attractions']:
  r,f=moments[x['H']];o=x['orbital'];v=f[0] if o==0 else add(sub(f[0],f[1]),mul(mul(iv(2*gam),sq(r[o-1])),f[2]));v=neg(mul(hc,v));overlap(V(x['contribution']),v);he.append(v)
 he=summ(he);overlap(V(proof['hydrogen_attraction_interval']),he);assert V(proof['hydrogen_attraction_interval'])==tuple(sum(F(w['contribution'][k])for w in proof['hydrogen_attractions'])for k in range(2))
 ne=[];assert [tuple(x['pair']) for x in proof['nuclear_pairs']]==list(itertools.combinations(range(nh+1),2))
 for x in proof['nuclear_pairs']:
  i,j=x['pair'];z=[sub(u,v) for u,v in zip(coords[i],coords[j])];r2=summ(sq(u) for u in z);ch=[Q if k==0 else 1 for k in (i,j)];assert x['charges']==ch and r2[0]>0;overlap(V(x['r2']),r2)
  for w,v in zip(x['r'],z):overlap(V(w),v)
  q=div(iv(ch[0]*ch[1]),sqrt(r2));overlap(V(x['value']),q);ne.append(q)
 ne=summ(ne);overlap(V(proof['nuclear_interval']),ne);assert V(proof['nuclear_interval'])==tuple(sum(F(w['value'][k])for w in proof['nuclear_pairs'])for k in range(2))
 u=summ([one,pe,he,ne]);st=V(proof['U_total_interval']);assert st==tuple(sum(F(proof[w][k])for w in ('onebody_interval','pair_interval','hydrogen_attraction_interval','nuclear_interval'))for k in range(2));overlap(st,u);assert st[1]-st[0]<=F(1,10**8) and V(proof['U_physical_interval'])==tuple(x/fac for x in st)
 tick=F(-(-st[1].numerator*10**10//st[1].denominator),10**10);assert F(row['upper_total'])==tick and F(row['upper_physical'])==tick/fac and tick>=u[0] and tick>=F(row['raw_lower'])
 # Actual CPP parameters from both independently parsed input conventions.
 ca=rec['casino_main'].splitlines();am,*rr=map(F,(' '.join(ca[1:])).split());mo=rec['molpro_main'].strip().rstrip(';').split(',');assert len(mo)==6 and mo[0].strip()==el and mo[1].strip()=='2' and not mo[3].strip() and not mo[4].strip()
 assert am==F(mo[2])>0 and len(rr)==4 and len(set(rr))==1 and rr[0]>0 and F(mo[5])>0
 assert cp['cpp_parameters']==dict(alpha=str(am),radii=list(map(str,rr)),gamma=str(F(mo[5])),molpro_type=2,optional_terms_empty=True,casino_equal_positive_cutoffs=True,alpha_equal=True)
 assert cp['direction']=='E_CPP<=E_noCPP' and cp['transfer_kind']==cpp['kind']=='OPERATOR-ORDER-UPPER-ONLY' and row['kind']=='VARIATIONAL-TRIAL' and cp['donor_id']==cpp['paired_donor_id']==row['id'] and cp['donor_row_sha']==cpp['paired_donor_sha']==sha(C(row))
 assert cp['full_field_square']=='-alpha/2*||sum electron cutoff fields - sum nuclear fields||^2 <= 0' and cp['one_body_square']=='-alpha/2*sum electron cutoff field norms squared <= 0' and all(cp[k] is True for k in ('equal_cutoffs_angular_correction_zero','shared_form_domain','no_cpp_evaluation'))
 for k in ('N','N_up','N_dn','Q','core','heavy_Z','element','factor','nH','geometry_tokens','model','upper_total','upper_physical','negative','lower_sanity','status'):
  assert cpp[k]==row[k]
 assert row['status']=='PASS' and row['lower_sanity'] and row['negative']==(tick<0) and F(cpp['upper_total'])>=F(cpp['raw_lower'])
 print(el,'full256 ERI',len(pairs),'pairs',18*N,'signed central terms',3*(nh+1),'coords',3*nh,'moments',nh*N,'H attractions',len(proof['nuclear_pairs']),'nuclear pairs, total overlap and CPP order PASS',flush=True)
g=J(P/'GENERIC.json');raw=J(P/'GENERIC-PILOT.json');assert g['controls']==[x['name'] for x in J(P/'CONTROLS.json')['controls']] and len(g['controls'])==90
assert H(P/'GENERIC-PILOT.json')==g['pilot_sha'] and (P/'GENERIC-PILOT.json').stat().st_size==g['pilot_bytes']
for v,j in zip(raw['records'],g['pilots']):assert len(C(v['nocpp_row']))==j['nocpp_bytes'] and len(C(v['cpp_row']))==j['cpp_bytes'] and j['whole_ns']>=sum(j[k] for k in ('ingress_ns','proof_ns','nocpp_writer_ns','cpp_writer_ns'));enc(v)
for a0,b0 in zip(J(P/'CONTROLS.json')['controls'],raw['control_records']):
 assert a0['name']==b0['name'] and a0['expected']==b0['expected']==b0['actual'] and b0['status']=='PASS' and (not b0['subchecks'] if a0['expected']=='ACCEPT' else set(a0['expected'].split('/'))<=set(b0['subchecks']))
assert len(raw['control_records'])==90
m=manifest(P/'GENERIC-FINAL.sha256',137);pre=manifest(P/'PRELOCK-GENERIC.sha256',128);assert set(pre)<=set(m) and all(m[k]==v for k,v in pre.items())
n=J(R/'GENERIC-NATIVE.json');x=J(X/'A-GENERIC-DIRECT-NATIVE.json');a=J(P/'AUTH-GENERIC.json');r=J(P/'GENERIC-root-receipt.json');d=J(R/'GENERIC-DISPOSITION.json')
assert H(X/'A-GENERIC-DIRECT-NATIVE.json')=='b4004bb2f5828a3746050241c325d3a44a1a2ee8e5ee3c3778bab8c5d9ba89be' and n['native_exit']==x['exit_code']==0 and n['guard_stop']==x['guard_stop']==None and n['remaining_processes']==x['remaining_processes']==[]
assert d['final_sha']==H(P/'GENERIC-FINAL.sha256') and d['native_sha']==r['native_sha']==H(R/'GENERIC-NATIVE.json')
assert n['auth_sha']==H(P/'AUTH-GENERIC.json') and n['prelock_sha']==H(P/'PRELOCK-GENERIC.sha256') and r['result_sha']==H(P/'GENERIC.json')
for f in (P/'GENERIC-monitor.json',R/'GENERIC-MONITOR.jsonl'):assert H(f)==n['monitor_sha']
assert H(X/'A-GENERIC-MONITOR.jsonl')==x['monitor_sha'] and H(X/'A-GENERIC.stdout')==x['stdout_sha'] and H(X/'A-GENERIC.stderr')==x['stderr_sha']
for k in ('start_ns','hard_ns','start_mono_ns','hard_mono_ns','combined_start_ns','combined_hard_ns','combined_start_mono_ns','combined_hard_mono_ns'):assert a[k]==n[k]==r[k]==x['clock'][k]
assert n['hard_ns']-n['start_ns']==90*10**9 and n['combined_hard_ns']-n['combined_start_ns']==900*10**9 and n['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=x['observed_exit_epoch_ns']<n['hard_ns']
assert n['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=x['observed_exit_monotonic_ns']<n['hard_mono_ns']
assert 0<n['native_cpu_s']<90 and 0<x['native_cpu_s']<90 and n['samples']==n['proc_samples']>0 and x['samples']>0 and max(n['peak_AS'],n['peak_RSS'],n['aggregate_HWM'],x['peak_AS_bytes'],x['peak_RSS_bytes'],x['wait4_HWM_bytes']+x['root_parent_HWM_bytes'])<256*2**20 and max(n['peak_scratch'],x['peak_owned_bytes'])<28*2**20
q=28*(max(v['whole_ns'] for v in g['pilots'])+2*g['writer_proxy']['writer_ns'])+15*10**9
assert q==g['qualification_ns']==r['qualification_ns']<180*10**9 and 0<g['elapsed_ns']<=r['elapsed_ns']<90*10**9
b=(P/'GENERIC-WRITER-PROXY.bin').read_bytes();assert len(b)==131072 and sha(b)==g['writer_proxy']['sha']=='6d4c2110b239ca0bcf155435232ecbe174a7fd18ef0beffa8330ef5f74a4fd1b'
existing=sum((P/k).stat().st_size for k in set(pre)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin'})
assert g['projected_bytes']==existing+28*131072+262144<28*2**20
print('90 controls exact roster actual native0, all roles/native/outer clocks/caps, Q',q,'projection',g['projected_bytes'],'GFINAL',d['final_sha'],'PASS',flush=True)

common={k:v for k,v in pre.items()if k not in ('checker.py','SOURCE-REVIEW.md','OWNERSHIP.json')};assert len(common)==125 and sha(''.join(common[k]+'  '+k+'\n'for k in sorted(common)).encode())=='11e193e0a1d0770d43efe3c433ed51a8aa3dd19b5af45bef94ef7393ac5b1373'
assert (P/'GENERIC-WRITER-PROXY.dat').read_bytes()==b
assert len(manifest(P/'FIXTURE-MANIFEST.sha256',25))==25
assert set(x.name for x in P.iterdir())==set(m)|{'GENERIC-FINAL.sha256'}
print('native',H(R/'GENERIC-NATIVE.json'),'root',H(P/'GENERIC-root-receipt.json'),'actor',H(R/'GENERIC-ACTOR-OBSERVED.json'))

assert pre['checker.py']==a['checker_sha'] and pre['OWNERSHIP.json']==a['ownership_sha'] and pre['SOURCE-REVIEW.md']==a['review_sha'] and pre['POSTCLAIM-AUDIT.json']==a['audit']
assert r['authorization_sha']==H(P/'AUTH-GENERIC.json') and r['prelock_sha']==H(P/'PRELOCK-GENERIC.sha256') and r['exit_code']==0 and r['guard_stop'] is None and r['status']=='PASS' and r['observed_exit_epoch_ns']==n['observed_exit_epoch_ns'] and r['observed_exit_monotonic_ns']==n['observed_exit_monotonic_ns']
assert max(n['observed_exit_epoch_ns']-n['start_ns'],n['observed_exit_monotonic_ns']-n['start_mono_ns'])==r['elapsed_ns']
assert n['stdout_sha']==H(P/'GENERIC.stdout') and n['stderr_sha']==H(P/'GENERIC.stderr') and (P/'GENERIC.stderr').read_bytes()==b''
actor=J(R/'GENERIC-ACTOR-OBSERVED.json');assert x['actor_sha']==actor['controller_sha']==H(pathlib.Path('/tmp/eCEPP28-production-recovery-root-controller-active-v1.py')) and x['disposition_sha']==actor['disposition_sha']==H(R/'GENERIC-DISPOSITION.json') and actor['status']=='PASS' and actor['exit_code']==0 and actor['guard_stop']is None and actor['remaining_processes']==[]
