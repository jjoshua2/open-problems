import json,hashlib,pathlib,math,struct,itertools
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=120
P=pathlib.Path('/tmp/Molecule9-LaneB-actual-20270102');R=pathlib.Path('/tmp/Molecule9-root-native-20270102/B');D=pathlib.Path('/tmp/Molecule9-parent-direct-20270102')
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
J=lambda p:json.loads(p.read_bytes())
C=lambda o:(json.dumps(o,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
assert H(D/'B-GENERIC-DIRECT-NATIVE.json')=='3c4d641c40f329fda5a125d813cf17870afdf498b3a4a31b4eb40e874a91d264'
g=J(P/'GENERIC.json');gp=J(P/'GENERIC-PILOT.json');rr=J(P/'GENERIC-root-receipt.json');n=J(R/'GENERIC-NATIVE.json');ob=J(R/'GENERIC-ACTOR-OBSERVED.json');ext=J(D/'B-GENERIC-DIRECT-NATIVE.json');a=J(P/'AUTH-GENERIC.json')
assert rr['native_sha']==H(R/'GENERIC-NATIVE.json') and rr['result_sha']==H(P/'GENERIC.json') and rr['authorization_sha']==H(P/'AUTH-GENERIC.json') and rr['prelock_sha']==H(P/'PRELOCK-GENERIC.sha256') and rr['checker_sha']==H(P/'checker.py') and rr['review_sha']==H(P/'SOURCE-REVIEW.md')
assert g['pilot_sha']==H(P/'GENERIC-PILOT.json') and g['pilot_bytes']==(P/'GENERIC-PILOT.json').stat().st_size
manifest={k:h for h,k in (l.split('  ',1) for l in (P/'GENERIC-FINAL.sha256').read_text().splitlines())}
assert len(manifest)==80 and all(H(P/k)==h for k,h in manifest.items()) and set(manifest)=={p.name for p in P.iterdir()}-{'GENERIC-FINAL.sha256'}
assert J(R/'GENERIC-DISPOSITION.json')['final_sha']==H(P/'GENERIC-FINAL.sha256')
for x in (n,ob,ext):assert x['status']=='PASS' and x['guard_stop'] is None and not x['remaining_processes']
assert n['native_exit']==ob['exit_code']==ext['exit_code']==0 and n['samples']==n['proc_samples']>0 and ext['samples']>0 and n['peak_AS']<256*2**20 and n['peak_RSS']<256*2**20 and n['aggregate_HWM']<256*2**20 and ext['peak_AS_bytes']<256*2**20 and ext['peak_RSS_bytes']<256*2**20 and ext['peak_owned_bytes']<28*2**20 and n['peak_scratch']<32*2**20
assert n['monitor_sha']==H(R/'GENERIC-MONITOR.jsonl') and ext['monitor_sha']==H(D/'B-GENERIC-MONITOR.jsonl') and ob['disposition_sha']==ext['disposition_sha']==H(R/'GENERIC-DISPOSITION.json')
for k in ['start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns']:assert n[k]==a[k]==rr[k]==ext['clock'][k]
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==90*10**9 and a['combined_hard_ns']-a['combined_start_ns']==a['combined_hard_mono_ns']-a['combined_start_mono_ns']==900*10**9
for k in ['ns','mono_ns']:
 st=a['start_'+k];hd=a['hard_'+k];ek='observed_exit_epoch_ns' if k=='ns' else 'observed_exit_monotonic_ns';assert st<=n[ek]==rr[ek]<=ob[ek]==ext[ek]<hd
assert rr['elapsed_ns']==max(n['observed_exit_epoch_ns']-a['start_ns'],n['observed_exit_monotonic_ns']-a['start_mono_ns'])
ps=g['pilots'];Q=2*(9*max(x['proof_ns']for x in ps)+18*max(x['ingress_ns']for x in ps)+9*max(g['writer_proxy']['writer_ns'],*(x['writer_ns']for x in ps)))+15*10**9
assert Q==g['qualification_ns']==rr['qualification_ns']<180*10**9
assert H(P/'GENERIC-WRITER-PROXY.bin')==g['writer_proxy']['sha'] and (P/'GENERIC-WRITER-PROXY.bin').stat().st_size==g['writer_proxy']['bytes']==131072
prior=set(manifest)-{'GENERIC.json','GENERIC-monitor.json','GENERIC-root-receipt.json'}
# projected stage prior to writing summary
assert g['projected_bytes']==sum((P/k).stat().st_size for k in prior)+9*131072+262144<28*2**20
spec=J(P/'CONTROLS.json')['controls'];multi={29:3,43:2,55:2,58:2,63:2,64:3,65:2,67:2,68:4,70:2,71:2,72:3,73:2,74:2,76:2,82:2}
assert len(spec)==len(g['controls'])==len(gp['control_evidence'])==83
for i,(s,v) in enumerate(zip(spec,gp['control_evidence']),1):
 e=s['expected'];want=[] if e=='ACCEPT' else e.split('/') if '/' in e else [e]*multi.get(i,1)
 assert v=={'name':s['name'],'status':'PASS','reasons':want},(i,v,want)
assert g['controls']==[s['name'] for s in spec]
def M(x):
 v=F(x);return mp.mpf(v.numerator)/v.denominator
def within(s,x):
 a,b=map(M,s);return a<=x<=b
def chk(s,x,tag):
 assert within(s,x),(tag,s,mp.nstr(x,110))
def df(n):return math.prod(range(1,n+1,2))
def eri(inds):
 ps=[(j,k-1) for j,k in enumerate(inds) if k];v=F()
 for bits in itertools.product((0,1),repeat=len(ps)):
  m=[0]*3;d=[0]*3;w=F(1)
  for (j,k),z in zip(ps,bits):
   if z:d[k]+=1;w*=F(1 if j<2 else -1,2)
   else:m[k]+=1
  if any(x%2 for x in m+d):continue
  J=sum(d)//2
  v+=w*math.prod(F(df(n-1),4**(n//2)) for n in m)*F(2**J*math.factorial(J)*math.prod(df(n-1) for n in d),df(2*J+1))
 return 2*2**(len(ps)//2)*v
T={t:eri(t) for t in itertools.product(range(4),repeat=4)}
alpha=mp.mpf(1)/16;gamma=2*alpha;C0=2*mp.sqrt(gamma/mp.pi)
occ=[(s,j) for s in (0,1) for j in range(4)]
def radial(l,n,beta):
 return gamma**(l+mp.mpf('1.5'))*mp.gamma(l+(n+1)/mp.mpf(2))/((gamma+M(beta))**(l+(n+1)/mp.mpf(2))*mp.gamma(l+mp.mpf('1.5')))
def boy(t,k):return mp.hyp1f1(k+mp.mpf('.5'),k+mp.mpf('1.5'),-t)/(2*k+1)
ref=J(P/'FIXTURE-ARMOR.json');op=gp['open_spin_control'];assert op['roster']==ref['open_spin_control'] and op['main'].encode()==(P/'OPEN-SPIN-X-main.json').read_bytes()==op['pin'].encode()==(P/'OPEN-SPIN-X-pin.json').read_bytes()
assert op['occupation']==[[0,0],[0,1],[1,0]] and op['same_spin_pair_count']==1 and op['highest_weight'] is True
for v,(i,j) in zip(op['pairs'],itertools.combinations(range(3),2)):
 s,x=op['occupation'][i];u,y=op['occupation'][j];a0=T[x,x,y,y];b0=T[x,y,x,y] if s==u else 0
 assert v==dict(key=[i,j],same_spin=s==u,direct_coefficient=str(a0),exchange_coefficient=str(b0),net_coefficient=str(a0-b0))
for i,x in enumerate(gp['records']):
 tag=('BFD-X','CCECP-X','STU-X')[i]; row=x['row'];p=row['proof']
 assert x['index']==i and hashlib.sha256(C(row)).hexdigest() and len(C(row))==ps[i]['bytes']
 assert x['main'].encode()==(P/(tag+'-main.json')).read_bytes()==x['pin'].encode()==(P/(tag+'-pin.json')).read_bytes()
 assert x['ecp_main'].encode()==(P/(tag+'-main.dat')).read_bytes()==x['ecp_pin'].encode()==(P/(tag+'-pin.dat')).read_bytes()
 assert x['source_bytes']==len(x['main'].encode())>8192 and x['coefficient_bytes']==len(x['ecp_main'].encode())>70653
 src=json.loads(x['main']);params=src['params'];assert params['N_up']==params['N_dn']==4 and src['n_electrons']==8
 if i==1:assert params['variant']=='ccecp' and params['variant_note']=='ccECP on the second-row atoms (Na-Ar) only; first-row atoms and H all-electron' and 'core_electrons' not in params
 assert len(p['one_body'])==8 and p['occupation']==[list(z) for z in occ] and p['S_z']=='0' and p['highest_weight']
 assert p['orbital_metric']==[[str(int(j==k)) for k in range(4)] for j in range(4)]
 assert len(p['coulomb_coefficients'])==256 and {tuple(k):F(v) for k,v in p['coulomb_coefficients']}==T
 assert p['d_harmonic_overlap']==[['0']*4]*5
 # independent parse of exact X section raw text, preserving all terms.
 raw=x['ecp_main'].split('\nECP\n',1)[1];sec=raw.split('X nelec 2',1)[1].strip().splitlines();tab=[];k=None
 for l in sec:
  l=l.strip()
  if not l:continue
  a=l.split()
  if a[0]=='X':k=a[1].lower();tab.append([k,[]])
  elif len(a)==3 and a[0] in ('1','2','3'):tab[-1][1].append([int(a[0]),str(F(a[1])),str(F(a[2]))])
  else:break
 assert tab==p['ecp_terms'],(tag,tab,p['ecp_terms'])
 one=mp.mpf(0);cnt=0
 for v,(s,j) in zip(p['one_body'],occ):
  l=int(j!=0);assert (v['spin'],v['orbital'],v['l'])==(s,j,l)
  kin=alpha*(mp.mpf('1.5')+l);nu=-4*radial(l,1,0);chk(v['kinetic'],kin,'kin');chk(v['nuclear'],nu,'nuc ECP');u=kin+nu
  expected=[(k,n,b,c) for k,terms in tab if k in ('ul','s' if l==0 else 'p') for n,b,c in terms]
  assert [(z['channel'],z['n'],z['beta'],z['coefficient']) for z in v['terms']]==expected
  for w,(k,n,b,c) in zip(v['terms'],expected):
   r0=radial(l,n,b);chk(w['radial'],r0,'radial');val=M(c)*r0;chk(w['value'],val,'term');u+=val;cnt+=1
  dd=[(k,n,b,c) for k,terms in tab if k=='d' for n,b,c in terms];assert len(v['d_zero_terms'])==len(dd)
  for w,(k,n,b,c) in zip(v['d_zero_terms'],dd):
   r0=radial(l,n,b);chk(w['radial'],r0,'D radial');chk(w['radial_signed'],M(c)*r0,'D signed');assert w['value']==['0','0'] and w['angular']=='0'
  chk(v['total'],u,'one orbital');one+=u
 chk(p['one_body_total'],one,'one total')
 coords=[]
 for k,z in enumerate(p['coordinate_hulls']):
  assert z['site']==k and z['tokens']==row['geometry_tokens'][k]['r']
  c=[]
  for t,dc,bc,bt,h in zip(z['tokens'],z['decimal'],z['binary64'],z['binary64_bits'],z['hulls']):
   f=F(t);fv=F(float(f));assert F(dc)==f and F(bc)==fv and bt==struct.pack('>d',float(f)).hex() and F(h[0])<=min(f,fv)<=max(f,fv)<=F(h[1]);c.append(M(f))
  coords.append(c)
 hy=mp.mpf(0);mom={}
 for z in p['hydrogen_displacements']:
  j=z['site'];d=[x-y for x,y in zip(coords[j],coords[0])];t=gamma*sum(x*x for x in d);fs=[boy(t,k)for k in range(3)];mom[j]=(d,fs)
  chk(z['t'],t,'boys arg');chk(z['C'],C0,'C')
  for h,v in zip(z['displacement'],d):chk(h,v,'disp')
  for h,v in zip(z['squared_components'],d):chk(h,v*v,'disp square')
  for h,v in zip(z['boys'],fs):chk(h,v,'boys')
 assert len(p['hydrogen_attractions'])==32 and [tuple(z['key'])for z in p['hydrogen_attractions']]==[(i,j)for i in range(8)for j in range(1,5)]
 for z in p['hydrogen_attractions']:
  k,j=z['key'];s,o=occ[k];assert (z['spin'],z['orbital'])==(s,o);d,fs=mom[j];v=-C0*(fs[0] if o==0 else fs[0]-fs[1]+2*gamma*d[o-1]**2*fs[2]);chk(z['value'],v,'H term');hy+=v
 chk(p['hydrogen_total'],hy,'H total')
 nuc=mp.mpf(0);charges=[4,1,1,1,1]
 assert len(p['nuclear_pairs'])==10 and [tuple(z['key'])for z in p['nuclear_pairs']]==list(itertools.combinations(range(5),2))
 for z in p['nuclear_pairs']:
  j,k=z['key'];d=[x-y for x,y in zip(coords[j],coords[k])];r2=sum(x*x for x in d);v=charges[j]*charges[k]/mp.sqrt(r2)
  assert z['charges']==[charges[j],charges[k]] and z['numerator']==charges[j]*charges[k];chk(z['squared_distance'],r2,'r2');chk(z['distance'],mp.sqrt(r2),'R');chk(z['value'],v,'nuclear');nuc+=v
 chk(p['nuclear_total'],nuc,'nuc total')
 fac=mp.sqrt(alpha/mp.pi);q=F()
 assert len(p['pairs'])==28 and [tuple(z['key']) for z in p['pairs']]==list(itertools.combinations(range(8),2))
 for z in p['pairs']:
  j,k=z['key'];s,u=occ[j];ss,v=occ[k];A=T[u,u,v,v];B=T[u,v,u,v] if s==ss else F();net=A-B;assert (F(z['direct_coefficient']),F(z['exchange_coefficient']),F(z['net_coefficient']))==(A,B,net)
  chk(z['direct'],fac*M(A),'direct');chk(z['exchange'],fac*M(B),'exchange');chk(z['contribution'],fac*M(net),'net');q+=net
 assert F(p['pair_coefficient_total'])==q and p['same_spin_pairs']==12;ee=fac*M(q);chk(p['pair_total'],ee,'EE total')
 total=one+hy+nuc+ee;chk(p['U_total_interval'],total,'total');chk(p['U_physical_interval'],total/8,'physical')
 L,U=map(F,p['U_total_interval']);tick=F(-(-(U*10**10).numerator//(U*10**10).denominator),10**10)
 assert U-L<=F(1,10**8) and F(row['upper_total'])==tick and F(row['upper_physical'])==tick/8 and F(row['raw_lower'])<=tick and row['status']=='PASS'
 print('PASS',tag,'ROW',len(C(row)),'onebody terms',cnt,'full ERI/pairs/H/nuclear',256,28,32,10,'upper',row['upper_total'])
print('PASS all83 & four escape reasons, open spin, root/native, Q',Q,'projection',g['projected_bytes'],'final',H(P/'GENERIC-FINAL.sha256'))
