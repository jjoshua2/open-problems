import json,hashlib,pathlib,math,struct,itertools,re,csv,io
from decimal import Decimal
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=120
P=pathlib.Path('/tmp/Molecule9-LaneB-actual-20270102');R=pathlib.Path('/tmp/Molecule9-root-native-20270102/B');D=pathlib.Path('/tmp/Molecule9-parent-direct-20270102')
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
G=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
J=lambda p:json.loads(p.read_bytes())
C=lambda o:(json.dumps(o,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
assert H(D/'B-TARGET-DIRECT-NATIVE.json')=='e8d68d2728befeb2be2fd58136332a7842d134b892b3981a94a2366280cfc53f'
g=J(P/'GENERIC.json');rr=J(R/'TARGET-root-receipt.json');n=J(R/'TARGET-NATIVE.json');ob=J(R/'TARGET-ACTOR-OBSERVED.json');ext=J(D/'B-TARGET-DIRECT-NATIVE.json');a=J(P/'AUTH-TARGET.json');ad=J(P/'TARGET-ADMISSION.json');summary=J(P/'TARGET.json')
assert rr['native_sha']==H(R/'TARGET-NATIVE.json') and rr['result_sha']==H(P/'TARGET.json') and rr['authorization_sha']==H(P/'AUTH-TARGET.json') and a['prelock_sha']==H(P/'PRELOCK-TARGET.sha256')==n['prelock_sha'] and a['checker_sha']==H(P/'checker.py') and a['review_sha']==H(P/'SOURCE-REVIEW.md') and a['ownership_sha']==H(P/'OWNERSHIP.json')
assert a['generic_final_sha']==H(P/'GENERIC-FINAL.sha256')=='0b0300615749405820b785eb61cfe6f0e7ac471b2dd8db52a738111445633fe6' and a['generic_review_sha']==H(P/'GENERIC-REVIEW.md')=='b2d8432ccd2ef5b64a80a89edd7eb25921d120c74f931daaae8207f3130db9bd' and a['target_admission_sha']==H(P/'TARGET-ADMISSION.json')
manifest={k:h for h,k in (l.split('  ',1) for l in (P/'TARGET-FINAL.sha256').read_text().splitlines())}
pre={k:h for h,k in (l.split('  ',1) for l in (P/'PRELOCK-TARGET.sha256').read_text().splitlines())}
assert len(manifest)==97 and all(H(P/k)==h for k,h in manifest.items()) and len(pre)==83 and all(manifest[k]==v for k,v in pre.items()) and set(manifest)=={p.name for p in P.iterdir()}-{'TARGET-FINAL.sha256'}
assert J(R/'TARGET-DISPOSITION.json')['final_sha']==rr['final_sha']==H(P/'TARGET-FINAL.sha256')
for x in (n,ob,ext):assert x['status']=='PASS' and x['guard_stop'] is None and not x['remaining_processes']
assert n['native_exit']==ob['exit_code']==ext['exit_code']==0 and n['samples']==n['proc_samples']>0 and ext['samples']>0 and n['peak_AS']<256*2**20 and n['peak_RSS']<256*2**20 and n['aggregate_HWM']<256*2**20 and ext['peak_AS_bytes']<256*2**20 and ext['peak_RSS_bytes']<256*2**20 and ext['peak_owned_bytes']<28*2**20 and n['peak_scratch']<32*2**20
assert n['monitor_sha']==H(R/'TARGET-MONITOR.jsonl')==rr['monitor_sha'] and ext['monitor_sha']==H(D/'B-TARGET-MONITOR.jsonl') and ob['disposition_sha']==ext['disposition_sha']==H(R/'TARGET-DISPOSITION.json')
for k in ['start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns']:assert n[k]==a[k]==rr[k]==ext['clock'][k]==ad[k]
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==180*10**9 and a['combined_hard_ns']-a['combined_start_ns']==a['combined_hard_mono_ns']-a['combined_start_mono_ns']==900*10**9
for k in ['ns','mono_ns']:
 st=a['start_'+k];hd=a['hard_'+k];ek='observed_exit_epoch_ns' if k=='ns' else 'observed_exit_monotonic_ns';assert st<=n[ek]<=ob[ek]==ext[ek]<hd
assert ad['status']=='QUALIFIED-BOTH' and ad['lane']=='B' and ad['prior_target']['status']=='PASS' and all(re.fullmatch('[0-9a-f]{64}',ad['prior_target'][k]) for k in ('final_sha','review_sha','native_sha','disposition_sha'))
bb=ad['generics']['B'];br=J(P/'GENERIC-root-receipt.json');assert bb['native_sha']==br['native_sha'] and bb['root_receipt_sha']==H(P/'GENERIC-root-receipt.json') and bb['review_sha']==a['generic_review_sha'] and bb['final_sha']==a['generic_final_sha'] and bb['qualification_ns']==g['qualification_ns']
assert a['combined_hard_ns']-a['start_ns']>=270*10**9 and a['combined_hard_mono_ns']-a['start_mono_ns']>=270*10**9 and g['qualification_ns']<180*10**9
assert summary['status']=='PASS' and summary['lane']=='B' and summary['qualified_count']==len(summary['rows'])==9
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

roster=J(P/'ROSTER.json');low={z['instance']:z for z in csv.DictReader(io.StringIO((P/'CURRENT-LOWER.csv').read_text()))};assert len(low)==1868
upper=set()
for l in (P/'CURRENT-UPPER.md').read_text().splitlines():
 if l.startswith('|'):
  v=l.split('|')[1].strip().strip(chr(96)).split()
  if v:upper.add(v[0].strip(chr(96)))
assert G((P/'CURRENT-LOWER.csv').read_bytes())=='e62e795968c0c28c730a4c78d1324512d4bb8c86' and G((P/'CURRENT-UPPER.md').read_bytes())=='cbe5e9d31b0d2f0a95396095e96d489dfbf47b3a'
def toks(x):
 if isinstance(x,Decimal):return str(x)
 if isinstance(x,list):return [toks(z) for z in x]
 if isinstance(x,dict):return {k:toks(v) for k,v in x.items()}
 return x
counts=[];negatives=0
for i,x in enumerate(roster['rows']):
 path=P/f'ROW-{i}.json';row=J(path);p=row['proof'];desc=summary['rows'][i];r=low[x['id']]
 assert len(path.read_bytes())<=131072 and H(path)==desc['row_sha'] and len(path.read_bytes())==desc['bytes'] and desc==dict(id=row['id'],row_sha=H(path),bytes=len(path.read_bytes()),status=row['status'],upper_physical=row['upper_physical'],upper_total=row['upper_total'],negative=row['negative'])
 raw=(P/f'SOURCE-{i}-main.json').read_bytes();assert raw==(P/f'SOURCE-{i}-pin.json').read_bytes() and H(P/f'SOURCE-{i}-main.json')==x['source_sha']==row['source_sha'] and G(raw)==x['source_git']==row['source_git'] and len(raw)==x['source_bytes']
 src=json.loads(raw,parse_float=Decimal);assert toks({k:v for k,v in src.items() if k!='rows'})==x['model'];params=src['params'];m=x['model'];geom=toks(params['geometry']);assert row['geometry_tokens']==geom and row['id']==x['id']==src['instance_id'] and row['geometry_id']==x['id'].split('_q0_',1)[0]
 e=x['heavy'];Q=x['heavy_Z']-x['core'];N=src['n_electrons'];up=params['N_up'];dn=params['N_dn'];nH=len(geom)-1;heavy=next(j for j,z in enumerate(geom) if z['el']==e)
 assert all(z['el']=='H' for j,z in enumerate(geom) if j!=heavy) and Q+nH==N and N==up+dn and row['N']==N and row['Q']==Q and row['core']==x['core']==10 and row['element']==e and row['heavy_Z']==x['heavy_Z'] and row['N_up']==up and row['N_dn']==dn and row['nH']==nH and row['factor']==N and row['variant']==params['variant']
 if x['source_style']=='QUEST_SECOND_ROW_MASK':assert e in ('Cl','S') and params['variant']=='ccecp' and params['variant_note']=='ccECP on the second-row atoms (Na-Ar) only; first-row atoms and H all-electron' and 'core_electrons' not in params
 else:assert x['source_style']=='EXPLICIT_ONE_HEAVY' and params['core_electrons']==10
 if e=='Mg':assert (up,dn)==(2,1)
 assert x['id'] not in upper and r['proof_key']==x['lower']['proof_key'] and F(r['physical_lower_exact'])==F(x['lower']['physical_lower_exact'])==F(row['active_lower']) and F(r['storage_total_lower_exact'])==F(x['lower']['storage_total_lower_exact'])==F(row['raw_lower'])==N*F(row['active_lower']) and F(r['storage_per_physical_factor'])==N
 occ=[(s,j)for s,count in [(0,up),(1,dn)] for j in range(count)]
 assert len(p['one_body'])==N and p['occupation']==[list(z)for z in occ] and F(p['S_z'])==F(up-dn,2) and p['highest_weight'] and p['orbital_metric']==[[str(int(j==k))for k in range(4)]for j in range(4)]
 assert {tuple(k):F(v)for k,v in p['coulomb_coefficients']}==T and len(p['coulomb_coefficients'])==256 and p['d_harmonic_overlap']==[['0']*4]*5
 # independently restore selected full raw coefficient section using literal source boundaries
 typ=x['ecp'];ef=(P/(typ.upper()+'-v213.dat')).read_bytes();meta=roster['coefficient_sources'][typ];assert ef==(P/(typ.upper()+'-v215.dat')).read_bytes() and len(ef)==meta['bytes'] and hashlib.sha256(ef).hexdigest()==meta['sha'] and G(ef)==meta['git']
 body=re.split(r'(?m)^ECP\s*$',ef.decode('ascii'))[1];body=re.split(r'(?m)^END\s*$',body)[0];heads=list(re.finditer(r'(?m)^([A-Z][a-z]?)\s+nelec\s+(\d+)\s*$',body));jj=next(j for j,z in enumerate(heads)if z[1]==e);sec=body[heads[jj].start():heads[jj+1].start()if jj+1<len(heads)else len(body)].strip();assert hashlib.sha256(sec.encode()).hexdigest()==x['section']['sha']==row['section_sha'] and len(sec.encode())==x['section']['bytes'] and heads[jj][2]=='10'
 tab=[]
 for l in sec.splitlines()[1:]:
  a0=l.split()
  if not a0:continue
  if a0[0]==e:tab.append([a0[1].lower(),[]])
  else:assert len(a0)==3;tab[-1][1].append([int(a0[0]),str(F(a0[1])),str(F(a0[2]))])
 assert tab==p['ecp_terms'] and [[k.upper(),[str(n)for n,b,c in z]]for k,z in tab]==[[z['name'],z['powers']]for z in x['section']['channels']]
 one=mp.mpf(0);cnt=0
 for v,(s,j) in zip(p['one_body'],occ):
  l=int(j!=0);assert (v['spin'],v['orbital'],v['l'])==(s,j,l)
  kin=alpha*(mp.mpf('1.5')+l);nu=-Q*radial(l,1,0);chk(v['kinetic'],kin,'kin');chk(v['nuclear'],nu,'nuc ECP');u=kin+nu
  expected=[(k,n,b,c)for k,terms in tab if k in ('ul','s'if l==0 else'p')for n,b,c in terms]
  assert [(z['channel'],z['n'],z['beta'],z['coefficient'])for z in v['terms']]==expected
  for w,(k,n,b,c)in zip(v['terms'],expected):
   r0=radial(l,n,b);chk(w['radial'],r0,'radial');val=M(c)*r0;chk(w['value'],val,'term');u+=val;cnt+=1
  dd=[(k,n,b,c)for k,terms in tab if k=='d'for n,b,c in terms];assert len(v['d_zero_terms'])==len(dd)
  for w,(k,n,b,c)in zip(v['d_zero_terms'],dd):
   r0=radial(l,n,b);chk(w['radial'],r0,'D radial');chk(w['radial_signed'],M(c)*r0,'D signed');assert w['value']==['0','0'] and w['angular']=='0'
  chk(v['total'],u,'orbital');one+=u
 chk(p['one_body_total'],one,'one total')
 cd=[];cb=[]
 for j,z in enumerate(p['coordinate_hulls']):
  assert z['site']==j and z['tokens']==geom[j]['r'] and z['el']==geom[j]['el']
  c=[];b=[]
  for t,dc,bc,bt,h in zip(z['tokens'],z['decimal'],z['binary64'],z['binary64_bits'],z['hulls']):
   f=F(t);fv=F(float(f));assert F(dc)==f and F(bc)==fv and bt==struct.pack('>d',float(f)).hex() and F(h[0])<=min(f,fv)<=max(f,fv)<=F(h[1]);c.append(M(f));b.append(M(fv))
  cd.append(c);cb.append(b)
 fac=mp.sqrt(alpha/mp.pi);q=F()
 assert len(p['pairs'])==N*(N-1)//2 and [tuple(z['key'])for z in p['pairs']]==list(itertools.combinations(range(N),2))
 for z in p['pairs']:
  j,k=z['key'];s,u=occ[j];ss,v=occ[k];A=T[u,u,v,v];B=T[u,v,u,v]if s==ss else F();net=A-B;assert (F(z['direct_coefficient']),F(z['exchange_coefficient']),F(z['net_coefficient']))==(A,B,net) and z['same_spin']==(s==ss)
  chk(z['direct'],fac*M(A),'direct');chk(z['exchange'],fac*M(B),'exchange');chk(z['contribution'],fac*M(net),'net');q+=net
 assert F(p['pair_coefficient_total'])==q and p['same_spin_pairs']==up*(up-1)//2+dn*(dn-1)//2;ee=fac*M(q);chk(p['pair_total'],ee,'EE total')
 for coords in (cd,cb):
  hy=mp.mpf(0);mom={}
  for z in p['hydrogen_displacements']:
   j=z['site'];assert z['heavy']==heavy;d=[x-y for x,y in zip(coords[j],coords[heavy])];t=gamma*sum(x*x for x in d);fs=[boy(t,k)for k in range(3)];mom[j]=(d,fs)
   chk(z['t'],t,'boys arg');chk(z['C'],C0,'C')
   for h,v in zip(z['displacement'],d):chk(h,v,'disp')
   for h,v in zip(z['squared_components'],d):chk(h,v*v,'disp square')
   for h,v in zip(z['boys'],fs):chk(h,v,'boys')
  assert len(p['hydrogen_attractions'])==N*nH and [tuple(z['key'])for z in p['hydrogen_attractions']]==[(k,j)for k in range(N)for j in range(nH+1)if j!=heavy]
  for z in p['hydrogen_attractions']:
   k,j=z['key'];s,o=occ[k];assert (z['spin'],z['orbital'])==(s,o);d,fs=mom[j];v=-C0*(fs[0]if o==0 else fs[0]-fs[1]+2*gamma*d[o-1]**2*fs[2]);chk(z['value'],v,'H term');hy+=v
  chk(p['hydrogen_total'],hy,'H total')
  nuc=mp.mpf(0);charges=[Q if j==heavy else 1 for j in range(nH+1)]
  assert len(p['nuclear_pairs'])==nH*(nH+1)//2 and [tuple(z['key'])for z in p['nuclear_pairs']]==list(itertools.combinations(range(nH+1),2))
  for z in p['nuclear_pairs']:
   j,k=z['key'];d=[x-y for x,y in zip(coords[j],coords[k])];r2=sum(x*x for x in d);v=charges[j]*charges[k]/mp.sqrt(r2);assert z['charges']==[charges[j],charges[k]] and z['numerator']==charges[j]*charges[k];chk(z['squared_distance'],r2,'r2');chk(z['distance'],mp.sqrt(r2),'R');chk(z['value'],v,'nuclear');nuc+=v
  chk(p['nuclear_total'],nuc,'nuc total');total=one+hy+nuc+ee;chk(p['U_total_interval'],total,'total');chk(p['U_physical_interval'],total/N,'physical')
 L,U=map(F,p['U_total_interval']);tick=F(-(-(U*10**10).numerator//(U*10**10).denominator),10**10)
 assert U-L<=F(1,10**8) and F(row['upper_total'])==tick and F(row['upper_physical'])==tick/N and F(row['raw_lower'])<=tick and row['status']=='PASS' and row['negative']==(tick<0)
 negatives+=row['negative'];counts.append((N,cnt,len(p['pairs']),len(p['hydrogen_attractions']),len(p['nuclear_pairs'])))
 print('PASS row',i,'counts',counts[-1],'bytes',len(path.read_bytes()),'sha',H(path))
assert negatives==summary['negative_count']==9
print('PASS all9, negative',negatives,'sum ERI',9*256,'total pair/H/nuclear',tuple(sum(v[k]for v in counts)for k in (2,3,4)),'final',H(P/'TARGET-FINAL.sha256'))
