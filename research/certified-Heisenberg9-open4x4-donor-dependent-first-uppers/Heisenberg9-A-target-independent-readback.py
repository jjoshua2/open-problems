import pathlib,json,hashlib,csv,collections
from fractions import Fraction as F
S=pathlib.Path('/tmp/Heisenberg9-open4x4-donor-dependent-upper-LaneA-actual-20270102')
R=pathlib.Path('/tmp/Heisenberg9-open4x4-donor-dependent-upper-root-native-20270102/A')
D=pathlib.Path('/tmp/Heisenberg9-open4x4-donor-dependent-upper-A-parent-direct-20270102')
def h(b):return hashlib.sha256(b).hexdigest()
def H(p):return h(p.read_bytes())
def j(p):return json.loads(p.read_bytes())
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def mf(p):
 d={}
 for line in p.read_text().splitlines():
  x,n=line.split('  ');assert n not in d and H(S/n)==x;d[n]=x
 return d
m=mf(S/'TARGET-FINAL.sha256');pre=mf(S/'PRELOCK-TARGET.sha256');gm=mf(S/'GENERIC-FINAL.sha256')
assert set(m)|{'TARGET-FINAL.sha256'}=={p.name for p in S.iterdir()} and len(pre)==len(gm)+2 and len(m)==len(pre)+14 and all(m[k]==v for k,v in pre.items()) and all(pre[k]==v for k,v in gm.items())
g=j(S/'GENERIC.json');pilot=j(S/'GENERIC-PILOT.json');rr=j(S/'GENERIC-root-receipt.json');ga=j(S/'AUTH-GENERIC.json');a=j(S/'AUTH-TARGET.json');n=j(R/'TARGET-NATIVE.json');o=j(D/'TARGET-DIRECT-NATIVE.json');t=j(S/'TARGET.json');tr=j(R/'TARGET-root-receipt.json')
assert H(D/'TARGET-DIRECT-NATIVE.json')=='8d7d670a6d6850680364ae0b647c0c97dc43370b26564aa8e7ad2b51c1c770d7'
assert a['generic_final_sha']==H(S/'GENERIC-FINAL.sha256') and a['generic_review_sha']==H(S/'GENERIC-REVIEW.md')=='60d4384833a3c3986dbff5fe18795182e11fcf3402e8b23f68068f05b493206d' and a['generic_root_receipt_sha']==H(S/'GENERIC-root-receipt.json')
assert tr['status']=='PASS' and tr['result_sha']==H(S/'TARGET.json') and tr['final_sha']==H(S/'TARGET-FINAL.sha256') and tr['native_sha']==H(R/'TARGET-NATIVE.json') and tr['monitor_sha']==H(R/'TARGET-MONITOR.jsonl') and tr['authorization_sha']==H(S/'AUTH-TARGET.json') and o['disposition_sha']==H(R/'TARGET-DISPOSITION.json')
assert n['auth_sha']==H(S/'AUTH-TARGET.json') and n['prelock_sha']==H(S/'PRELOCK-TARGET.sha256') and a['checker_sha']==H(S/'checker.py') and a['review_sha']==H(S/'SOURCE-REVIEW.md')
assert t['status']==n['status']==o['status']=='PASS' and type(n['native_exit'])is int and n['native_exit']==0 and type(o['exit_code'])is int and o['exit_code']==0 and n['guard_stop'] is o['guard_stop'] is None and not n['remaining_processes'] and not o['remaining_processes']
for k in ('start_ns','hard_ns','start_mono_ns','hard_mono_ns'):assert a[k]==rr[k]==ga[k]==n[k]==o['clock'][k]
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==180*10**9
assert a['start_ns']<rr['observed_exit_epoch_ns']<n['launch_epoch_ns']<n['observed_exit_epoch_ns']<o['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<rr['observed_exit_monotonic_ns']<n['launch_mono_ns']<n['observed_exit_monotonic_ns']<o['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert min(a['hard_ns']-n['launch_epoch_ns'],a['hard_mono_ns']-n['launch_mono_ns'])>g['qualification_ns']
assert max(o['peak_AS_bytes'],o['peak_RSS_bytes'],o['wait4_HWM_bytes']+o['root_parent_HWM_bytes'],n['aggregate_HWM'],n['peak_AS'],n['peak_RSS'])<128<<20 and max(o['peak_owned_bytes'],n['peak_scratch'])<16<<20 and o['samples']>0 and n['samples']>0
for k,path in [('monitor_sha','TARGET-MONITOR.jsonl'),('stdout_sha','TARGET.stdout'),('stderr_sha','TARGET.stderr')]:assert o[k]==H(D/path)
assert n['monitor_sha']==H(R/'TARGET-MONITOR.jsonl') and n['stdout_sha']==H(S/'TARGET.stdout') and n['stderr_sha']==H(S/'TARGET.stderr')
dep=pilot['donor_dependency'];B=F(dep['pauli_numerator'],dep['norm']*4*16);assert B==F(dep['B4'])
low={z['instance']:z for z in csv.DictReader(open(S/'CURRENT-LOWER.csv'))};upper={line.split('|')[1].strip() for line in (S/'CURRENT-UPPER.md').read_text().splitlines() if line.startswith('|')};roster=j(S/'ROSTER.json')['rows']
assert len(roster)==len(t['rows'])==t['qualified_count']==9
for i,r in enumerate(roster):
 q=S/f'ROW-{i}.json';row=j(q);pr=row['proof'];L=row['L'];N=L*L;boundary=row['boundary'];assert row['N']==N and row['id']==r['id'] and row['J2'] is None and boundary in ('O','P')
 a0=(S/f'SOURCE-{i}-main.json').read_bytes();b0=(S/f'SOURCE-{i}-pin.json').read_bytes();obj=json.loads(a0);assert a0==b0 and len(a0)==r['source_bytes'] and h(a0)==row['source_sha'] and git(a0)==row['source_git']==r['source_git'] and r['main_pin_exact'] is True
 assert all(obj[k]==v for k,v in r['metadata'].items()) and obj['model']=='Heisenberg' and obj['lattice']=='square' and obj['params']=={} and obj['n_sites']==N and obj['boundary']==boundary
 assert row['id'] not in upper and all(low[row['id']][k]==v for k,v in r['lower'].items()) and row['active_lower']==r['lower']['physical_lower_exact'] and row['raw_lower']==r['lower']['storage_total_lower_exact']
 coords=[[x,y] for x in range(L) for y in range(L)];assert row['coords']==coords
 edges=set()
 # reverse/mixed direction independent neighbor traversal
 for x,y in coords:
  for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
   xx,yy=x+dx,y+dy
   if boundary=='P':xx%=L;yy%=L
   if 0<=xx<L and 0<=yy<L:edges.add(tuple(sorted((x*L+y,xx*L+yy))))
 assert row['nn']==[list(e)+[1] for e in sorted(edges)] and not row['nnn']
 k=L//4;blocks=[[x*L+y for x in range(x0,x0+4) for y in range(y0,y0+4)] for x0 in range(0,4*k,4) for y0 in range(0,4*k,4)]
 blocks += [[x*L+y for x in range(x0,x0+2) for y in range(y0,y0+2)] for x0 in range(0,L,2) for y0 in range(0,L,2) if x0>=4*k or y0>=4*k]
 assert row['blocks']==blocks
 tag={s:z for z,v in enumerate(blocks) for s in v};assert len(tag)==N and sum(map(len,blocks))==N
 assert [[u,v,'NN',tag[u],tag[v]] for u,v in sorted(edges)]==row['edge_classes']
 count=collections.Counter(tag[u] for u,v in edges if tag[u]==tag[v])
 assert pr['block_census']==[[len(v),count[z],0] for z,v in enumerate(blocks)] and all(count[z]==(24 if len(v)==16 else 4) for z,v in enumerate(blocks))
 assert pr['big']==k*k and pr['small']==len(blocks)-k*k and pr['dimers']==0 and pr['embedding']['all_cross_means_zero'] is True and pr['embedding']['quotient']==[] and pr['donor_dependency']==dep
 # Local proofs equal to frozen independently audited generic exact receipts.
 assert all(pr[label]==pilot['records'][0]['row']['proof'][label] for label in ('local_plaquette','local_singlet'))
 total=16*k*k*B-2*pr['small'];U=total/N
 assert F(pr['physical_total'])==total and F(row['upper_physical'])==U and F(row['upper_total'])==4*total and row['factor']==4*N and F(row['raw_lower'])==4*N*F(row['active_lower']) and F(row['active_lower'])<=U<0
 assert F(row['class_floor'])==F(-13,24) and row['class_exclusion']==(U<F(-13,24)) and F(row['thermal_sufficient'])==F(10,7)*(F(-13,24)-U)
 sr=t['rows'][i];assert sr['row_sha']==H(q) and sr['bytes']==q.stat().st_size<=max(x['bytes'] for x in g['pilots']) and all(sr[k]==row[k] for k in ('id','upper_total','upper_physical','status','class_exclusion','thermal_sufficient'))
 print(row['id'],'N',N,'edges',len(edges),'bigsmall',pr['big'],pr['small'],'U',U,'thermal',row['thermal_sufficient'])
assert sum((S/k).stat().st_size for k in m)<14<<20
print('PASS',len(pre),len(m),'all9 strict depth>=3, all9 positive sufficient thermal','FINAL',H(S/'TARGET-FINAL.sha256'),'native',H(R/'TARGET-NATIVE.json'),'outer',H(D/'TARGET-DIRECT-NATIVE.json'))
