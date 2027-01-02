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
 proof=rec['row']['proof'];r=rec['roster'];row=rec['row'];idx=rec['index'];kind=r['ecp'];label='SOURCE-'+str(idx)
 b=(P/(label+'-main.json')).read_bytes();c=(P/(kind.upper()+'-v213.dat')).read_bytes()
 assert b==(P/(label+'-pin.json')).read_bytes() and c==(P/(kind.upper()+'-v215.dat')).read_bytes()
 assert (sha(b),git(b),len(b))==(r['source_sha'],r['source_git'],r['source_bytes']) and (sha(c),git(c),len(c))==(r['coefficient_sha'],r['coefficient_git'],r['coefficient_bytes'])
 source=json.loads(b,parse_float=Decimal);p=source['params'];N=r['N'];Q=r['Q'];hN=r['nH'];half=N//2
 assert source['instance_id']==r['id'] and source['model']=='Molecule' and source['lattice']=='molecule' and source['boundary']=='O' and source['n_sites']==hN+1 and source['n_electrons']==N
 assert p['N_up']==r['N_up'] and p['N_dn']==r['N_dn'] and (('core_electrons' not in p and p['variant_note']=='ccECP on the second-row atoms (Na-Ar) only; first-row atoms and H all-electron' and r['element'] in ('Cl','S')) if r['source_style']=='QUEST_SECOND_ROW_MASK' else p['core_electrons']==r['core']) and p['charge']==0 and p['basis']=='none' and p['variant']==r['variant'] and Q+hN==N
 assert r['geometry_tokens']==[{'el':x['el'],'r':[v if type(v)is int else str(v) for v in x['r']]} for x in p['geometry']]
 assert p['formula']==r['formula'] and p['name']==r['name'] and p['geometry_source']==r['geometry_source']
 import re
 x=c.decode().split('\nECP\n')[1].split('\nEND')[0];m=list(re.finditer(r'^([A-Za-z]{1,2})[ \t]+nelec[ \t]+([0-9]+)[ \t]*$',x,re.M));i=next(i for i,w in enumerate(m) if w[1]==r['element'])
 t=x[m[i].start():m[i+1].start() if i+1<len(m) else len(x)].strip()
 assert sha(t.encode())==r['section_sha'] and int(m[i][2])==r['core'] and len(t.encode())==r['section_bytes']
 channels={}
 for l in t.splitlines()[1:]:
  w=l.split()
  if w[0]==r['element']:k=w[1].lower();channels[k]=[]
  else:channels[k].append((int(w[0]),F(w[1]),F(w[2])))
 assert [dict(name=k.upper(),powers=[str(n) for n,b,c in ls]) for k,ls in channels.items()]==r['ordered_channels']
 if kind=='bfd':assert sum(c for n,b,c in channels['ul'] if n==1)==Q
 if kind=='stu':assert channels['ul']==[(2,F(1),F(0))]
 assert all(r[k]==row[k] for k in ('id','N','N_up','N_dn','Q','heavy_Z','core','element','nH','source_git','source_sha','section_sha','ecp','variant','geometry_id','geometry_tokens','active_lower','raw_lower','factor'))
 assert row['status']=='PASS' and row['lower_sanity'] is True and row['factor']==N and F(row['active_lower'])*N==F(row['raw_lower'])
 assert [(x['channel'],[(n,F(b),F(c)) for n,b,c in x['rows']]) for x in proof['channels']]==list(channels.items())
 occ=[(s,i) for s,n in enumerate((r['N_up'],r['N_dn'])) for i in range(n)]
 assert proof['occupations']==[list(x) for x in occ] and proof['twice_S']==r['N_up']-r['N_dn'] and F(proof['S_z'])==F(r['N_up']-r['N_dn'],2) and proof['overlap']==[[str(int(i==j)) for j in range(4)] for i in range(4)]
 assert {tuple(k):F(v)/2 for k,v in proof['coulomb_coefficients']}==table
 pairs=[];paircoef=F(0)
 for i,j in itertools.combinations(range(N),2):
  si,x=occ[i];sj,y=occ[j];J0=table[x,x,y,y];K=table[x,y,y,x];same=si==sj;net=J0-K*same;paircoef+=net
  pairs.append(dict(i=i,j=j,direct=str(J0),exchange=str(K),same_spin=same,net=str(net)))
 assert pairs==proof['pairs'] and len(pairs)==N*(N-1)//2 and proof['same_spin_count']==sum(n*(n-1)//2 for n in (r['N_up'],r['N_dn'])) and paircoef==F(proof['pair_coefficient'])
 scale=mul(iv(2),sqrt(div(iv(a),pi)));overlap(V(proof['internal_pair_scale']),scale);pe=mul(iv(paircoef),scale);overlap(V(proof['pair_interval']),pe)
 oe=[]
 for x,(s,o) in zip(proof['onebody'],proof['occupations']):
  l=int(o!=0);assert (x['spin'],x['orbital'],x['l'],F(x['kinetic']))==(s,o,l,a*(F(3,2)+l));nuc=mul(iv(-Q),radial(l,1,F(0)));overlap(V(x['nuclear']),nuc);terms=[]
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
 h=proof['heavy_index'];assert p['geometry'][h]['el']==r['element']
 moments={}
 for m in proof['hydrogen_moments']:
  i=m['H'];r=[sub(u,v) for u,v in zip(coords[i],coords[h])];t=mul(iv(gam),summ(sq(u) for u in r));overlap(V(m['t']),t);ff=[boys(t,k) for k in range(3)]
  for x,y in zip(m['F'],ff):overlap(V(x),y)
  for x,y in zip(m['r'],r):overlap(V(x),y)
  moments[i]=(r,ff)
 assert sorted(moments)==[i for i in range(hN+1) if i!=h]
 hc=mul(iv(2),sqrt(div(iv(gam),pi)));he=[];assert [(x['H'],x['spin'],x['orbital']) for x in proof['hydrogen_attractions']]==[(h,s,o) for h in sorted(moments) for s,o in proof['occupations']]
 for x in proof['hydrogen_attractions']:
  r,f=moments[x['H']];o=x['orbital'];v=f[0] if o==0 else add(sub(f[0],f[1]),mul(mul(iv(2*gam),sq(r[o-1])),f[2]));v=neg(mul(hc,v));overlap(V(x['contribution']),v);he.append(v)
 he=summ(he);overlap(V(proof['hydrogen_attraction_interval']),he)
 ne=[];assert [tuple(x['pair']) for x in proof['nuclear_pairs']]==list(itertools.combinations(range(hN+1),2))
 for x in proof['nuclear_pairs']:
  i,j=x['pair'];z=[sub(u,v) for u,v in zip(coords[i],coords[j])];r2=summ(sq(u) for u in z);ch=[Q if k==h else 1 for k in (i,j)];assert x['charges']==ch and r2[0]>0;overlap(V(x['r2']),r2)
  for w,v in zip(x['r'],z):overlap(V(w),v)
  q=div(iv(ch[0]*ch[1]),sqrt(r2));overlap(V(x['value']),q);ne.append(q)
 ne=summ(ne);overlap(V(proof['nuclear_interval']),ne)
 u=summ([one,pe,he,ne]);st=V(proof['U_total_interval']);overlap(st,u);assert st[1]-st[0]<=F(1,10**8) and V(proof['U_physical_interval'])==tuple(x/N for x in st)
 tick=F(-(-st[1].numerator*10**10//st[1].denominator),10**10);assert F(row['upper_total'])==tick and F(row['upper_physical'])==tick/N and tick>=u[1] and tick>=F(row['raw_lower'])
 assert row['negative']==(tick<0)
 assert len(proof['onebody'])==N and len(proof['coordinate_hulls'])==hN+1 and len(proof['hydrogen_attractions'])==N*hN
 print(idx,'full physical proof independent PASS',flush=True)
 return tick

R0=J(P/'ROSTER.json');low={x['instance']:x for x in __import__('csv').DictReader((P/'CURRENT-LOWER.csv').open())};summary=J(P/'TARGET.json');assert summary['status']=='PASS' and summary['qualified_count']==9 and len(summary['rows'])==9
ends=[]
Z={'Na':11,'Mg':12,'Al':13,'S':16,'Cl':17}
for i,v in enumerate(R0['rows']):
 o=v['model'];g=o['params'];e=v['heavy'];z=Z[e];c=v['core'];N=o['n_electrons'];k=v['ecp'];p=R0['coefficient_sources'][k];sec=p['sections'][e];l=v['lower'];lowerrow=low[v['id']];assert sec==v['section'] and z==v['heavy_Z'] and l['absent'] is True
 assert all(l[x]==lowerrow[x] for x in l if x!='absent') and F(l['storage_per_physical_factor'])==N
 r=dict(index=i,id=v['id'],N=N,N_up=g['N_up'],N_dn=g['N_dn'],Q=z-c,heavy_Z=z,core=c,element=e,nH=o['n_sites']-1,source_git=v['source_git'],source_sha=v['source_sha'],source_bytes=v['source_bytes'],ecp=k,variant=g['variant'],geometry_id=v['id'].split('_q0_',1)[0],geometry_tokens=g['geometry'],geometry_source=g['geometry_source'],formula=g['formula'],name=g['name'],active_lower=l['physical_lower_exact'],raw_lower=l['storage_total_lower_exact'],factor=N,section_sha=sec['sha'],section_bytes=sec['bytes'],ordered_channels=sec['channels'],coefficient_sha=p['sha'],coefficient_git=p['git'],coefficient_bytes=p['bytes'],source_style=v['source_style'])
 f=P/f'ROW-{i}.json';row=J(f);z=summary['rows'][i];assert z==dict(id=v['id'],row_sha=H(f),bytes=f.stat().st_size,status=row['status'],upper_total=row['upper_total'],upper_physical=row['upper_physical'],negative=row['negative']) and f.stat().st_size<=131072
 tick=enc(dict(index=i,roster=r,row=row));ends.append([v['id'],row['upper_total'],row['upper_physical']])
 assert v['id'] not in {x.split('|')[1].strip().strip(chr(96)) for x in (P/'CURRENT-UPPER.md').read_text().splitlines() if x.startswith('|')}
n=J(R/'TARGET-NATIVE.json');x=J(X/'A-TARGET-DIRECT-NATIVE.json');a=J(P/'AUTH-TARGET.json');r=J(R/'TARGET-root-receipt.json');d=J(R/'TARGET-DISPOSITION.json')
m=manifest(P/'TARGET-FINAL.sha256',97);pre=manifest(P/'PRELOCK-TARGET.sha256',83);assert all(m[k]==v for k,v in pre.items())
assert H(X/'A-TARGET-DIRECT-NATIVE.json')=='424baf4264cf014079d378b817a101530c8752341bd8ab7a1b06fc831a4df829' and n['native_exit']==x['exit_code']==0 and n['guard_stop']==x['guard_stop']==None and n['remaining_processes']==x['remaining_processes']==[]
assert d['final_sha']==r['final_sha']==H(P/'TARGET-FINAL.sha256') and d['native_sha']==r['native_sha']==H(R/'TARGET-NATIVE.json')
assert n['auth_sha']==H(P/'AUTH-TARGET.json') and n['prelock_sha']==H(P/'PRELOCK-TARGET.sha256') and r['result_sha']==H(P/'TARGET.json')
assert H(R/'TARGET-MONITOR.jsonl')==n['monitor_sha'] and H(X/'A-TARGET-MONITOR.jsonl')==x['monitor_sha'] and H(X/'A-TARGET.stdout')==x['stdout_sha'] and H(X/'A-TARGET.stderr')==x['stderr_sha']
for k in ('start_ns','hard_ns','start_mono_ns','hard_mono_ns','combined_start_ns','combined_hard_ns','combined_start_mono_ns','combined_hard_mono_ns'):assert a[k]==n[k]==r[k]==x['clock'][k]
assert n['hard_ns']-n['start_ns']==180*10**9 and n['combined_hard_ns']-n['combined_start_ns']==900*10**9 and n['combined_hard_ns']-n['start_ns']>=450*10**9 and n['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=x['observed_exit_epoch_ns']<n['hard_ns']
assert n['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=x['observed_exit_monotonic_ns']<n['hard_mono_ns']
assert 0<n['native_cpu_s']<180 and 0<x['native_cpu_s']<180 and n['samples']==n['proc_samples']>0 and x['samples']>0 and max(n['peak_AS'],n['peak_RSS'],n['aggregate_HWM'],x['peak_AS_bytes'],x['peak_RSS_bytes'],x['wait4_HWM_bytes']+x['root_parent_HWM_bytes'])<256*2**20 and max(n['peak_scratch'],x['peak_owned_bytes'])<28*2**20
ad=J(P/'TARGET-ADMISSION.json');assert H(P/'TARGET-ADMISSION.json')==a['target_admission_sha'] and ad['status']=='QUALIFIED-BOTH' and ad['prior_target'] is None and ad['generics']['A']['final_sha']==H(P/'GENERIC-FINAL.sha256') and ad['generics']['A']['review_sha']==H(P/'GENERIC-REVIEW.md') and ad['generics']['A']['qualification_ns']==18176617968
assert sum(z['bytes'] for z in summary['rows'])+(P/'TARGET.json').stat().st_size<=9*131072+131072
negc=sum(F(x[1])<0 for x in ends);zeroc=sum(F(x[1])==0 for x in ends);assert negc==summary['negative_count']
print('PASS count',len(ends),'endpoint_vector_sha',sha(C(ends)),'final',d['final_sha'],flush=True)

# Exact closed actual stage and retained generic authority.
assert set(k.name for k in P.iterdir())==set(m)|{'TARGET-FINAL.sha256'}
g=manifest(P/'GENERIC-FINAL.sha256',80);assert set(g)<=set(pre) and all(pre[k]==v for k,v in g.items())
assert H(P/'GENERIC-FINAL.sha256')=='662057f7d295b366a4e815503c109cd4b76cdf49f27a734ca12f6f1ca46a53e6'
assert H(P/'GENERIC-REVIEW.md')=='0d53b8c0e86eb73789d1fd496e8cbaa37163ae5bf5897121aa7a8b05bca41647'
assert H(P/'checker.py')=='f2e8be60afc7b58aa8725a490b1f2e7e5de03d39b5ac318e5271b247f73e8ed6'
assert a['combined_hard_ns']==J(P/'AUTH-GENERIC.json')['combined_hard_ns'] and a['combined_start_ns']==J(P/'AUTH-GENERIC.json')['combined_start_ns']
assert a['combined_hard_ns']-a['start_ns']>18176617968+30*10**9
assert all(F(t)==0 or F(1,128)<=abs(F(t))<=4 for v in R0['rows'] for w in v['model']['params']['geometry'] for t in w['r'])
print('exact98 closed roles, 80 retained generic roles/review, unchanged original clock, coordinate guard PASS')
