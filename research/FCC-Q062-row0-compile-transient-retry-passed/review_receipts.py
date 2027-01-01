"""Read-only exact/float receipt audit; no ZIP access, target evaluation, or original checker import."""
import json,hashlib,math,struct,itertools,re
from pathlib import Path
from fractions import Fraction as F
S=Path('FCC-Q062-row0-compile-transient-actual-20270101');O=Path('FCC-Q062-row0-compile-transient-actual-outer-20270101')
def ck(ok,m):assert ok,m
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def J(p):return json.loads(p.read_bytes())
def JL(p):return [json.loads(x) for x in p.read_text().splitlines()]
def man(root,n,full=False):
 m={}
 for l in (root/n).read_text().splitlines():
  h,x=l.split('  ',1);q=root/x;ck(q.is_file() and not q.is_symlink() and x not in m and sha(q)==h,'manifest '+n+' '+x);m[x]=h
 ck(list(m)==sorted(m),'manifest ordered')
 if full:ck(set(m)=={str(p.relative_to(root)) for p in root.rglob('*') if p.is_file()}-{n},'manifest complete')
 return dict(sha256=sha(root/n),entries=len(m))
def flat(x):
 if isinstance(x,list):
  for y in x:yield from flat(y)
 else:yield x
def hd(xs):return hashlib.sha256(b''.join(struct.pack('<d',float.fromhex(x)) for x in flat(xs))).hexdigest()
def hlabel(xs):return hashlib.sha256(b''.join(struct.pack('<3q',*x) for x in xs)).hexdigest()
def near(a,b,t=1e-10):return math.isfinite(a) and math.isfinite(b) and abs(a-b)<=t
def fr(x):return F.from_float(x)
def hh(x):return fr(float.fromhex(x))
R=J(S/'TERMINAL.json');T=J(O/'OUTER-TERMINAL.json');ra=J(S/'ROOT-ACTUAL-AUTH.json');oa=J(O/'OUTER-AUTH.json')
N=229;EPS=F(1,2**44);claim=R['claim'];scope='Q062_ROW0_ACTUAL_DIAGNOSTIC_ONLY';st=R['start'];hard=R['hard'];archive='4c03a69476fdf359590177cd81f58128f3af23639713dfc13f22e5dfc03e983d'
ck(claim=='7f740de1fe3a1a4b0a2d6a67b05a9da8c8978e7e' and hard-st==600 and R['q']==T['q']=='Q062' and R['row']==T['row']==0 and R['scope']==T['scope']==scope and R['status']=='ACTUAL_COMPLETE_AWAITING_OUTER' and T['status']=='PASS_ACTUAL_AWAITING_SUPERVISOR_NATIVE_EXIT' and R['failure'] is T['failure'] is None and R['comparison_started'] is True,'root outer scope')
ck(ra['archive_sha256']==archive and ra['claim_commit']==oa['claim_commit']==claim and ra['scope']==oa['scope']==scope and ra['start_epoch']==oa['start_epoch']==st and ra['hard_epoch']==oa['hard_epoch']==hard and ra['cpu']==oa['cpu']==6,'root outer auth')
ck((ra['as_bytes'],ra['rss_bytes'],ra['scratch_bytes'],ra['free_bytes'],ra['cap_seconds'])==(1073741824,536870912,67108864,134217728,600),'fixed caps')
M={'root':man(S,'FINAL.sha256',True),'outer':man(O,'OUTER-FINAL.sha256',True),'root_prelock':man(S,'ROOT-PRELOCK.sha256'),'outer_prelock':man(O,'OUTER-PRELOCK.sha256')}
ck(T['root_final_sha256']==M['root']['sha256'] and T['root_native_exit']==0 and T['root_auth_sha256']==oa['root_auth_sha256']==sha(S/'ROOT-ACTUAL-AUTH.json') and oa['root_prelock_sha256']==ra['root_prelock_sha256']==M['root_prelock']['sha256'] and oa['outer_prelock_sha256']==M['outer_prelock']['sha256'],'outer manifests and root auth')
ck(sha(S/'root_actual.py')==ra['launcher_sha256']==oa['root_source_sha256'] and sha(O/'outer_actual.py')==oa['outer_source_sha256'] and sha(S/'ROOT-LAUNCHER-REVIEW.md')==ra['launcher_review_sha256'] and sha(O/'OUTER-REVIEW.md')==oa['outer_review_sha256'],'launcher and reviewer pins')
ck(all(sha(S/k)==h for k,h in ra['source_pins'].items()) and all(sha(S/k)==h for k,h in ra['generic_pins'].items()),'all source/generic pins')
for k,h in ra['runtime_pins'].items():ck(sha(Path(k))==h,'runtime binary pin')
ck(F(R['generic_forecast_s'])==F(25670829883104963789,134217728000000000)<=480,'generic immutable forecast')
ck(T['root_stdout_sha256']==sha(O/'ROOT.stdout') and T['root_stderr_sha256']==sha(O/'ROOT.stderr') and (O/'ROOT.stderr').stat().st_size==0,'root stdout/stderr')
external=J(Path('/tmp/fcc-q062-retry-outer.stdout'));ck(Path('/tmp/fcc-q062-retry-outer.exit').read_text().strip()=='0' and Path('/tmp/fcc-q062-retry-outer.stderr').stat().st_size==0 and external['outer_final_sha256']==M['outer']['sha256'] and external['outer_terminal_sha256']==sha(O/'OUTER-TERMINAL.json') and st<=R['end']<=T['end_epoch']<=external['final_epoch']<hard,'external native exit and terminal clock')
mon=JL(O/'MONITOR.jsonl');ck(len(mon)==T['monitor_rows']==1643 and all(mon[i]['epoch_ns']<mon[i+1]['epoch_ns'] for i in range(len(mon)-1)),'monitor chronology')
ck(all(st*10**9<=x['epoch_ns']<hard*10**9 and x['AS']<=ra['as_bytes'] and x['RSS']<=ra['rss_bytes'] and x['scratch']<=ra['scratch_bytes'] and x['free']>=ra['free_bytes'] for x in mon),'all outer live samples bounded')
ck(external['final_sample_count']>=T['sample_count_before_outer_closure']>=len(mon) and external['final_observed_peak']['AS']<=ra['as_bytes'] and external['final_observed_peak']['RSS']<=ra['rss_bytes'] and external['final_scratch']<=ra['scratch_bytes'] and external['min_free']>=ra['free_bytes'],'final peak caps')
ck(not (S/'native/.compile-tmp').exists(),'compiler transient removed')
phases=[('COMPILE','native','COMPILE.stdout'),('NM','native','NM.txt'),('LDD','native','LDD.txt'),('NATIVE','native','RESULT.json'),('FD','fd','RESULT.jsonl'),('ANALYTIC','analytic','RESULT.jsonl'),('COMPARE','compare','COMPARE.json')]
ck(len(R['receipts'])==len(phases),'all seven phases')
last=st;receipts={}
for rr,(label,l,out) in zip(R['receipts'],phases):
 ck(rr==J(S/l/(label+'-ROOT.json')) and rr['label']==label and rr['lane']==l and rr['exit']==0 and rr['guard_stop'] is None and rr['remaining']==[] and rr['max_processes']>=1,'phase native closure')
 ck(last<=rr['start_epoch']<rr['end_epoch']<hard and rr['elapsed_s']>0 and rr['aggregate_sample_AS']<=ra['as_bytes'] and rr['aggregate_sample_RSS']<=ra['rss_bytes'] and rr['child_HWM']<=ra['rss_bytes'] and rr['scratch']<=ra['scratch_bytes'],'phase resource clock')
 ck(rr['stdout_sha256']==sha(S/l/out) and rr['stderr_sha256']==sha(S/l/(label+'.stderr')),'phase output hashes')
 last=rr['end_epoch'];receipts[label]={k:rr[k] for k in ('elapsed_s','start_epoch','end_epoch','child_HWM','aggregate_sample_AS','aggregate_sample_RSS','scratch')}
 if label in ('NATIVE','FD','ANALYTIC','COMPARE'):
  a=J(S/l/f'AUTH-{label}.json');pre=man(S/l,'PRELOCK.sha256');fin=man(S/l,'FINAL.sha256',True);M[l]=fin
  ck(a['prelock_sha256']==pre['sha256'] and rr['argv'][-1]==sha(S/l/f'AUTH-{label}.json') and a['source_sha256']==sha(S/l/('compare_actual.py' if l=='compare' else l+'_actual.py')) and a['claim_commit']==claim and a['scope']==scope and a['q']=='Q062' and a['row']==0 and a['start_epoch']==st and a['hard_epoch']==hard and a['cpu']==6 and fin['sha256']==R['lane_manifests'][l],'phase auth/source/prelock')
  if l!='compare':ck(a['archive_sha256']==archive and a['archive_path']==ra['archive_path'],'exact archive role receipt')
  else:ck('archive_path' not in a and 'archive_sha256' not in a and a['lane_manifest_sha256']=={k:R['lane_manifests'][k] for k in ('native','fd','analytic')} and a['receipt_sha256']==R['raw_result_sha256'],'receipt-only comparator auth')
native=J(S/'native/RESULT.json');frs=JL(S/'fd/RESULT.jsonl');ars=JL(S/'analytic/RESULT.jsonl');cmp=J(S/'compare/COMPARE.json')
i=native['identity'];nc=native['fixtures'][0];c=nc['cases'][0];f=frs[1];b=frs[2];ar=ars[1];z=ar['analytic'];v=ar['ewald']
ck(i==frs[0]['identity']==ars[0]['identity'] and i['archive_sha256']==archive and i['manifest_sha256']=='eaa39623c54d7aec5b77e31f78a475fc74788fe2ed5ce03c95c1e6d22f7551ec' and i['q']=='Q062' and i['row']==0,'independent raw identity equality')
ck(i['instance']==dict(boundary='P',instance_id='HEG3D/fcc_229_P_229_0_30',lattice='fcc',model='HEG3D',n_sites=229,params=dict(N_dn=0,N_up=229,rs=30,twist='Gamma'),rows=[]),'actual instance')
ck(native['parser_controls']==frs[0]['parser_controls']==ars[0]['parser_controls'] and len(native['parser_controls'])==22 and all(x['status'] in ('PASS','REJECTED') for x in native['parser_controls']),'all parser control receipts')
ck(hd(nc['coords_hex'])==hd(f['x_hex'])==hd(ar['coords_hex'])==i['x0_sha256']==c['coordinates_sha256']==z['coordinate_sha256'],'coordinate custody')
ck(c['bank_sha256']==f['bank_sha256']==z['bank_sha256']=={k:hd(f['params'][k]) for k in ('cu','ce','pc','ps','T')},'exact bank hashes')
ck(nc['m_up']==f['m'] and len(nc['m_up'])==114 and nc['m_dn']==[] and hashlib.sha256(b''.join(struct.pack('<3q',*x) for x in f['m'])).hexdigest()==i['m_up_int_sha256'],'ordered orbitals')
ck(hd(f['params']['cap'])==i['parameter_sha256']['cap'] and f['params']['cap']==[i['cap_hex']],'actual cap custody')
for name,bank,slice0 in [('u_same','cu',slice(0,9)),('u_opp','cu',slice(9,None)),('eta_same','ce',slice(0,8)),('eta_opp','ce',slice(8,None)),('pc','pc',slice(None)),('ps','ps',slice(None)),('T','T',slice(None))]:
 ck(hd(f['params'][bank][slice0])==i['parameter_sha256'][name],'raw parameter '+name)
ck(nc['side_hex']==f['side_hex']==z['cell']['side_hex'] and nc['A_hex']==z['cell']['A_hex'] and nc['Ai_hex']==z['cell']['Ai_hex'] and nc['B_hex']==z['cell']['B_hex'],'cell source identity')
ck(list(flat(nc['A_hex']))==list(flat(f['A_hex'])) and list(flat(nc['Ai_hex']))==list(flat(f['Ai_hex'])) and list(flat(nc['B_hex']))==list(flat(f['nativeB_hex'])) and nc['modes']==f['primitive']==z['cell']['modes'] and nc['shell_ids']==f['sh']==z['cell']['shell_ids'],'independent metadata/reciprocal order')
# Existing exact pair receipts compared, not a new nearest search.
g=nc['geometry'];e=v['geometry'];ex=b['geo']['exact_base'];zg=z['geometry']
ck(len(g)==len(e['half_labels'])==N*(N-1)//2==26106,'all pair count')
upper=dict(zip(((ii,jj) for ii in range(N) for jj in range(ii+1,N)),e['half_labels']))
ll=[[-x for x in upper[jj,ii]] for ii in range(N) for jj in range(ii)]
ck([r[6] for r in g]==ll and [(r[0],r[1]) for r in g]==[(ii,jj) for ii in range(N) for jj in range(ii)] and all(sum(x)%2==0 for x in ll),'all exact pair labels')
ck(hlabel(ll)==nc['base_lower_labels_sha256']==ex['base_lower_labels_sha256']==ar['base_lower_labels_sha256'],'independent label hash')
cut=(hh(nc['Lc_hex'])/hh(nc['side_hex']))**2;gap=min(F(r[8])-F(r[7]) for r in g);margin=min(abs(F(r[7])-cut) for r in g)
ck(gap==F(ex['min_exact_gap'])==F(zg['exact_min_gap_over_a2'])==F(e['min_gap'])>EPS and margin==F(ex['min_exact_margin'])==F(zg['exact_min_cutoff_gap_over_a2'])>EPS,'exact pair gap/support')
ck(sum(r[5] for r in g)==zg['active_unordered']==b['geo']['active_pairs']==19272 and all(r[5]==(F(r[7])<cut) and F(r[7])>0 and F(r[8])-F(r[7])>EPS and abs(F(r[7])-cut)>EPS and abs(fr(r[2])-F(r[7]))<=EPS for r in g),'all pair directed receipts')
# Existing component and kinetic receipt arithmetic.
V,L,G,logE=c['raw_V_lap_gg_logabs'];K=-.5*(L+G);ref=float.fromhex(i['reference_real_hex'])
logs=[c['logabs'],logE,b['log'],z['logabs'],ref]
ck(max(logs)-min(logs)<=1e-8 and c['sign']==b['sign']==z['sign']==i['reference_sign']==-1,'signed log custody')
ck(len(z['gradient'])==687 and all(len(x['gradient'])==687 for x in z['components'].values()),'full 687 gradient census')
ck(all(near(x,math.fsum(q['gradient'][k] for q in z['components'].values())) for k,x in enumerate(z['gradient'])),'all gradient component closures')
ck(near(z['lap'],math.fsum(x['lap'] for x in z['components'].values())) and near(z['gg'],math.fsum(x*x for x in z['gradient'])) and near(z['logabs'],math.fsum(x['logabs'] for x in z['components'].values())),'full Lap/gg/log closures')
d=z['determinant_chain'];ck(near(z['components']['det']['lap'],d['grad_dot_B']+d['H_dot_JJT']) and d['inverse_residual']<=1e-7 and d['J_translation_error']<=1e-10 and d['B_translation_error']<=1e-10,'determinant full chain')
ck(near(K,c['K_total_Ha']) and near(z['K_total_Ha'],-.5*(z['lap']+z['gg'])) and near(V+K,c['E_total_Ha']),'kinetic formula')
zK=z['K_total_Ha'];zV=v['V'];diffs=dict(K=abs(K-zK)/N,L=abs(L-z['lap'])/N,G=abs(G-z['gg'])/N,V=abs(V-zV)/N,E=abs(V+K-zV-zK)/N)
ck(all(diffs[k]<=t for k,t in dict(K=2e-6,L=4e-6,G=4e-6,V=2e-7,E=3e-6).items()),'all physical comparison thresholds')
# FD only 8 selected directions at two fixed h, no full FD sum or target evaluation.
calls=[r for r in frs if r['event']=='capacity_call'];times=[r for r in frs if r['event']=='capacity_timing'];ds=[r for r in frs if r['event']=='capacity_direction']
expected=[(j,37*j%687,h,s) for j in range(8) for h in (.125,.0625) for s in (1,-1)]
ck([(r['j'],r['i'],r['h'],r['s']) for r in calls]==[(r['j'],r['i'],r['h'],r['s']) for r in times]==expected and len(ds)==16,'32 exact FD calls/order')
lookup={};base=list(flat(f['x_hex']));maxproxy=[0.,0.,0.]
for r in calls:
 p0=F(r['spacing']);old,new=r['changed_coordinate_hex'];h=fr(r['h']);idx=r['i']
 ck(p0>0 and abs(p0/h-1)<=F(1,2**40) and old==base[idx] and hh(new)-hh(old)==r['s']*p0,'shift exact represented spacing')
 shifted=base.copy();shifted[idx]=new;ck(hd(shifted)==r['coordinate_sha256'],'shift exactly one axis bytes')
 gg=r['geo'];ck(gg['ties']==gg['cutoff_near']==0 and 0<=gg['max_source_distance_error']<=float(EPS) and gg['min_nearest_separation']>float(EPS) and gg['min_cutoff_margin']>float(EPS) and gg['min_q']>0 and r['rcond']>=1e-6 and r['sign']==b['sign'] and abs(r['log']-b['log'])<=1 and math.fsum(r['terms'])==r['log'],'all shifted sign/condition/geometry')
 lookup[r['j'],r['h'],r['s']]=r
fdict={}
for r in ds:
 ep=lookup[r['j'],r['h'],1];em=lookup[r['j'],r['h'],-1];pp,mm=map(F,r['spacing']);ck((pp,mm)==(F(ep['spacing']),F(em['spacing'])),'direction spacing')
 fp=ep['log']-b['log'];fm=em['log']-b['log'];p0,m0=float(pp),float(mm);g0=(m0*fp/p0-p0*fm/m0)/(p0+m0);l0=2*(fp/p0+fm/m0)/(p0+m0);p1=2*(math.expm1(fp)/p0+math.expm1(fm)/m0)/(p0+m0)
 ck((g0,l0,p1)==(r['g'],r['L'],r['P']),'recorded FD formulas')
 E=fr(64*max(math.ulp(q['log']) for q in (ep,em,b)));bg=2*E*(mm/pp+pp/mm)/(pp+mm);q=[E,4*E/(pp*mm),12*E/(pp*mm),bg,2*abs(fr(g0))*bg+bg*bg]
 ck(E<=F(1,1024) and all(fr(x)>=y for x,y in zip(r['proxy'],q)) and max(r['proxy'][1:4])<=1e-5,'directed ULP proxy')
 for k,x in enumerate(r['proxy'][1:4]):maxproxy[k]=max(maxproxy[k],x)
 fdict[r['j'],r['h']]=r
mxco=[0.,0.,0.];mxan=[0.,0.,0.]
for j,s in enumerate(z['selected']):
 ck(s['direction']==37*j%687 and near(s['log_D1'],z['gradient'][s['direction']]) and near(s['log_D2'],math.fsum(s['component_D2'].values())) and near(s['psi_over_psi_D2'],s['log_D2']+s['log_D1']**2),'analytic selected closure')
 for k,(a0,b0) in enumerate((('g','log_D1'),('L','log_D2'),('P','psi_over_psi_D2'))):
  c0=abs(fdict[j,.125][a0]-fdict[j,.0625][a0]);a1=abs(fdict[j,.0625][a0]-s[b0]);ck(c0<=2e-5 and a1<=2e-5,'FD/analytic fixed gate');mxco[k]=max(mxco[k],c0);mxan[k]=max(mxan[k],a1)
ck(len(z['selected'])==8 and all(type(t['elapsed_ns']) is int and t['elapsed_ns']>0 for t in times),'FD actual timings')
# Existing directed ideal Ewald tail receipts; replay rational shell count/ratio aggregation only.
tail=v['tail'];counts=v['counts'];listing=v['listing'];terms=v['terms']
ck(counts==dict(real=26106,self=342,reciprocal=8576) and len(listing['labels'])==len(listing['integer_norms'])==8576 and len(terms['self_labels'])==342,'Ewald count')
lmin,lmax=map(F,listing['limit']);mm=listing['ideal_mm']
def norm(m):
 x,y,z=m;return (-x+y+z)**2+(x-y+z)**2+(x+y-z)**2
labels=[m for m in itertools.product(range(-mm,mm+1),repeat=3) if m>(0,0,0)]
ck(all(norm(m)<lmin or norm(m)>lmax for m in labels),'exact reciprocal cutoff unambiguous')
want=[list(m) for m in labels if norm(m)<lmin];ck(want==listing['labels'] and [norm(m) for m in want]==listing['integer_norms'],'exhaustive reciprocal receipt census')
ck(terms['self_labels']==[list(m) for m in itertools.product(range(-3,4),repeat=3) if m!=(0,0,0)],'self census')
ck(len(terms['self_terms'])==342 and len(terms['reciprocal_terms'])==len(terms['reciprocal_density2'])==8576 and all(math.isfinite(x) and x>=0 for x in terms['self_terms']+terms['reciprocal_terms']) and all(0<=x<=N*N*(1+1e-12) for x in terms['reciprocal_density2']),'term domains')
end=0
for block in terms['reciprocal_blocks']:
 ck(block['start']==end and end<block['end']<=8576,'block cover');end=block['end'];ck(near(block['sum'],math.fsum(terms['reciprocal_terms'][block['start']:end])),'block sum')
ck(end==8576 and near(v['reciprocal'],math.fsum(terms['reciprocal_terms'])) and near(v['self'],.5*N*math.fsum(terms['self_terms'])) and near(zV,math.fsum(v[k] for k in ('real','self','reciprocal','background'))),'Ewald arithmetic closure')
ck(tail['N']==N and F(tail['a'])==hh(z['cell']['side_hex']) and F(tail['kappa'])==hh(z['cell']['kappa_hex']),'directed represented tail constants')
upp=[]
for q,start in zip(tail['families'],(1,6,0)):
 ck(q['indices']==list(range(start,start+16)) and q['count']==16 and len(q['terms'])==16,'fixed tail 16+remainder')
 a0,b0=map(F,q['ratio']);a1,b1=map(F,q['next_ratio']);ck(0<=a1<=b1<a0<=b0<1,'tail ratio proof')
 rem=F(q['remainder'][1]);nex=F(q['next'][1]);fac=F(q['factor'][1]);total=F(q['upper'][1])
 ck(rem>=nex/(1-b0) and total>=fac*(sum(F(t[1]) for t in q['terms'])+rem),'directed tail remainder/aggregation')
 if q['name']=='pair':ck(tuple(map(F,q['factor']))==(F(N*(N-1),2),)*2,'pair factor')
 if q['name']=='self':ck(tuple(map(F,q['factor']))==(F(N,2),)*2,'self factor')
 upp.append(total)
tailhi=F(v['tail_upper']);ck(tailhi==F(tail['combined_per_e'][1]) and tailhi>=sum(upp)/N and 0<tailhi<=F(1,10**7),'strict ideal tail gate')
ck(cmp['status']=='PASS' and cmp['claim_commit']==claim and cmp['scope']==scope and cmp['q']=='Q062' and cmp['row']==0 and len(cmp['controls'])==20 and all(x['status'] in ('PASS','REJECTED') for x in cmp['controls']),'comparator scope/control')
ck(all(sha(S/k)==h for k,h in cmp['reviewed_source_pins'].items()) and cmp['receipt_sha256']==R['raw_result_sha256'],'comparator exact source/result pins')
ck(cmp['science']==dict(E_analytic_Ha=zK+zV,E_native_Ha=K+V,K_analytic_Ha=zK,K_native_Ha=K,N=N,V_analytic_Ha=zV,V_native_Ha=V,tail_upper_Ha_per_e=v['tail_upper']),'comparator science equality')
print(json.dumps(dict(status='PASS_FIXED_ROW_DIAGNOSTIC_ONLY',claim=claim,manifests=M,resources=dict(outer=external,root_phases=receipts,monitor_rows=len(mon)),identity=dict(archive_sha256=archive,row=0,q='Q062',sign=i['reference_sign'],logabs_native=c['logabs'],logabs_analytic=z['logabs'],logabs_fd=b['log'],stored_logabs=ref,logabs_max_difference=max(logs)-min(logs)),geometry=dict(pairs=26106,active=19272,reciprocal=8576,self=342,gap=str(gap),cutoff_margin=str(margin)),science=cmp['science'],per_e=dict(native_E=(K+V)/N,analytic_E=(zK+zV)/N,native_K=K/N,analytic_K=zK/N,native_V=V/N,analytic_V=zV/N),differences_per_e=diffs,fd=dict(max_coarse_fine=mxco,max_fine_analytic=mxan,max_proxy_BL_BP_BG=maxproxy,shifts=32,directions=8,max_elapsed_ns=max(t['elapsed_ns'] for t in times)),tail_upper=v['tail_upper'],comparison_sha256=sha(S/'compare/COMPARE.json'),raw_sha256=R['raw_result_sha256']),sort_keys=True,indent=2))
