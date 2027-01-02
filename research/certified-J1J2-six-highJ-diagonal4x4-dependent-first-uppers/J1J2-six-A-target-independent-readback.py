import pathlib,json,hashlib,csv,collections,tarfile
from fractions import Fraction as F
S=pathlib.Path('/tmp/J1J2-six-highJ-diagonal4x4-dependent-upper-LaneA-actual-20270102')
R=pathlib.Path('/tmp/J1J2-six-highJ-diagonal4x4-dependent-upper-root-native-20270102/A')
D=pathlib.Path('/tmp/J1J2-six-highJ-diagonal4x4-dependent-upper-A-parent-direct-20270102')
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
assert set(m)|{'TARGET-FINAL.sha256'}=={p.name for p in S.iterdir()} and len(pre)==len(gm)+2 and len(m)==len(pre)+11 and all(m[k]==v for k,v in pre.items()) and all(pre[k]==v for k,v in gm.items())
g=j(S/'GENERIC.json');pilot=j(S/'GENERIC-PILOT.json');rr=j(S/'GENERIC-root-receipt.json');ga=j(S/'AUTH-GENERIC.json');a=j(S/'AUTH-TARGET.json');n=j(R/'TARGET-NATIVE.json');o=j(D/'TARGET-DIRECT-NATIVE.json');t=j(S/'TARGET.json');tr=j(R/'TARGET-root-receipt.json')
assert H(D/'TARGET-DIRECT-NATIVE.json')=='5cefe5db56eb1050b3c58e917929de96d28261be7bb03b9faf0359c78b6f117a'
assert a['generic_final_sha']==H(S/'GENERIC-FINAL.sha256') and a['generic_review_sha']==H(S/'GENERIC-REVIEW.md')=='b1128b6d610ed17324c6f1d456152682fc4a7c9044d37fde34d8ce0d93817ed0' and a['generic_root_receipt_sha']==H(S/'GENERIC-root-receipt.json')
assert tr['status']=='PASS' and tr['result_sha']==H(S/'TARGET.json') and tr['final_sha']==H(S/'TARGET-FINAL.sha256') and tr['native_sha']==H(R/'TARGET-NATIVE.json') and tr['monitor_sha']==H(R/'TARGET-MONITOR.jsonl') and tr['authorization_sha']==H(S/'AUTH-TARGET.json') and o['disposition_sha']==H(R/'TARGET-DISPOSITION.json')
assert n['auth_sha']==H(S/'AUTH-TARGET.json') and n['prelock_sha']==H(S/'PRELOCK-TARGET.sha256') and a['checker_sha']==H(S/'checker.py') and a['review_sha']==H(S/'SOURCE-REVIEW.md')
assert t['status']==n['status']==o['status']=='PASS' and type(n['native_exit'])is int and n['native_exit']==0 and type(o['exit_code'])is int and o['exit_code']==0 and n['guard_stop'] is o['guard_stop'] is None and not n['remaining_processes'] and not o['remaining_processes']
for k in ('start_ns','hard_ns','start_mono_ns','hard_mono_ns'):assert a[k]==rr[k]==ga[k]==n[k]==o['clock'][k]
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9
assert a['start_ns']<rr['observed_exit_epoch_ns']<n['launch_epoch_ns']<n['observed_exit_epoch_ns']<o['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<rr['observed_exit_monotonic_ns']<n['launch_mono_ns']<n['observed_exit_monotonic_ns']<o['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert min(a['hard_ns']-n['launch_epoch_ns'],a['hard_mono_ns']-n['launch_mono_ns'])>g['qualification_ns']
assert max(o['peak_AS_bytes'],o['peak_RSS_bytes'],o['wait4_HWM_bytes']+o['root_parent_HWM_bytes'],n['aggregate_HWM'],n['peak_AS'],n['peak_RSS'])<128<<20 and max(o['peak_owned_bytes'],n['peak_scratch'])<16<<20 and o['samples']>0 and n['samples']>0
for k,path in [('monitor_sha','TARGET-MONITOR.jsonl'),('stdout_sha','TARGET.stdout'),('stderr_sha','TARGET.stderr')]:assert o[k]==H(D/path)
assert n['monitor_sha']==H(R/'TARGET-MONITOR.jsonl') and n['stdout_sha']==H(S/'TARGET.stdout') and n['stderr_sha']==H(S/'TARGET.stderr')
dep=pilot['donor_dependency'];B=F(dep['pauli_numerator'],dep['norm']*4*16);assert B==F(dep['B4']) and dep['symmetry']['zero_means'] is True
assert H(S/'DONOR-INDEPENDENT.tar.gz')==dep['archive_sha'] and all(H(S/k)==v for k,v in dep['source_packet'].items())
with tarfile.open(S/'DONOR-INDEPENDENT.tar.gz') as tf:
 seen={}
 for z in tf:
  if z.isdir():continue
  k=z.name.removeprefix('./');assert z.isfile() and k not in seen and '..' not in k.split('/');seen[k]=h(tf.extractfile(z).read())
assert len(seen)==9 and len(dep['members'])==8 and all(seen[k]==v for k,v in dep['members'].items())
low={z['instance']:z for z in csv.DictReader(open(S/'CURRENT-LOWER.csv'))};upper={line.split('|')[1].strip() for line in (S/'CURRENT-UPPER.md').read_text().splitlines() if line.startswith('|')};roster=j(S/'ROSTER.json')['rows']
assert len(roster)==len(t['rows'])==t['qualified_count']==6
class_count=0
for i,r in enumerate(roster):
 q=S/f'ROW-{i}.json';row=j(q);pr=row['proof'];L=10;N=100;J=F(row['J2']);assert row['N']==N and row['L']==L and row['id']==r['id'] and row['boundary']=='P' and J==F(str(r['metadata']['params']['J2']))
 a0=(S/f'SOURCE-{i}-main.json').read_bytes();b0=(S/f'SOURCE-{i}-pin.json').read_bytes();obj=json.loads(a0);assert a0==b0 and len(a0)==r['source_bytes'] and h(a0)==row['source_sha'] and git(a0)==row['source_git']==r['source_git'] and r['main_pin_exact'] is True
 assert all(obj[k]==v for k,v in r['metadata'].items()) and obj['model']=='J1J2' and obj['lattice']=='square' and obj['params']=={'J2':r['metadata']['params']['J2']} and obj['n_sites']==N and obj['boundary']=='P'
 assert row['id'] not in upper and all(low[row['id']][k]==v for k,v in r['lower'].items()) and row['active_lower']==r['lower']['physical_lower_exact'] and row['raw_lower']==r['lower']['storage_total_lower_exact']
 coords=[[x,y] for x in range(L) for y in range(L)];assert row['coords']==coords
 nn=set();diag=set()
 for x,y in coords:
  for dx,dy in ((1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,1),(1,-1),(-1,-1)):
   edge=tuple(sorted((x*L+y,((x+dx)%L)*L+(y+dy)%L)))
   (diag if dx and dy else nn).add(edge)
 assert row['nn']==[list(e)+[1] for e in sorted(nn)] and row['nnn']==[list(e)+[1] for e in sorted(diag)] and len(nn)==len(diag)==200 and not nn&diag
 def v(p,u,w):return ((p+u+w)%L)*L+(u-w)%L
 quotient=[[p,u,w,v(p,u,w)] for p in range(2) for u in range(10) for w in range(5)]
 assert len({z[-1] for z in quotient})==N and pr['embedding']['quotient']==quotient
 # Independently construct folded v neighbors, with shift ±5 at seam.
 for p,u,w,site in quotient:
  neigh={v(p,(u+1)%10,w),v(p,(u-1)%10,w),v(p,(u+5)%10,0) if w==4 else v(p,u,w+1),v(p,(u-5)%10,4) if w==0 else v(p,u,w-1)}
  assert neigh=={b if a==site else a for a,b in diag if site in (a,b)}
 blocks=[]
 for p in range(2):
  blocks.extend(sorted(v(p,u,w) for u in range(u0,u0+4) for w in range(4)) for u0 in (0,4))
  blocks.extend(sorted(v(p,u,w) for u in (8,9) for w in range(w0,w0+2)) for w0 in (0,2))
  blocks.extend(sorted(v(p,u,4) for u in (u0,u0+1)) for u0 in range(0,10,2))
 assert row['blocks']==blocks
 tag={s:z for z,vv in enumerate(blocks) for s in vv};assert len(tag)==N and sum(map(len,blocks))==N
 assert all(tag[u]!=tag[v] for u,v in nn)
 cl=[[u,v,'NN',tag[u],tag[v]] for u,v in sorted(nn)]+[[u,v,'NNN',tag[u],tag[v]] for u,v in sorted(diag)]
 assert cl==row['edge_classes']
 count=collections.Counter(tag[u] for u,v in diag if tag[u]==tag[v])
 assert pr['block_census']==[[len(vv),0,count[z]] for z,vv in enumerate(blocks)] and all(count[z]=={16:24,4:4,2:1}[len(vv)] for z,vv in enumerate(blocks))
 assert pr['big']==4 and pr['small']==4 and pr['dimers']==10 and pr['embedding']['all_cross_means_zero'] is True and pr['donor_dependency']==dep
 assert all(pr[label]==pilot['records'][0]['row']['proof'][label] for label in ('local_plaquette','local_singlet'))
 for label in ('local_plaquette','local_singlet'):
  z=pr[label];amp=dict(z['amplitudes']);norm=sum(c*c for c in amp.values());assert norm==z['norm']
  for site in range(z['n']):assert sum(c*c*(1 if mask>>site&1 else -1) for mask,c in amp.items())==0
  for u,w,val in z['pair_pauli']:
   z0=0
   for mask,c in amp.items():
    opp=((mask>>u)^(mask>>w))&1;z0+=c*c*(-1 if opp else 1)+ (2*c*amp.get(mask^(1<<u)^(1<<w),0) if opp else 0)
   assert F(z0,norm)==F(val)
 total=J*(4*16*B-4*2-10*F(3,4));U=total/N
 assert F(pr['physical_total'])==total and F(row['upper_physical'])==U and F(row['upper_total'])==4*total and row['factor']==4*N and F(row['raw_lower'])==4*N*F(row['active_lower']) and F(row['active_lower'])<=U<0
 if J>=1:
  floor=-13*J/24
  assert F(row['class_floor'])==floor and row['class_exclusion']==(U<floor)
  class_count+=int(row['class_exclusion'])
 else:assert row['class_floor'] is None and row['class_exclusion'] is False
 assert row['thermal_sufficient'] is None
 sr=t['rows'][i];assert sr['row_sha']==H(q) and sr['bytes']==q.stat().st_size<=max(x['bytes'] for x in g['pilots']) and all(sr[k]==row[k] for k in ('id','upper_total','upper_physical','status','class_exclusion','thermal_sufficient'))
 print(row['id'],'edges',len(nn),len(diag),'U',U,'class',row['class_exclusion'])
assert sum((S/k).stat().st_size for k in m)<14<<20
print('PASS',len(pre),len(m),'class strict',class_count,'of 3 eligible; FINAL',H(S/'TARGET-FINAL.sha256'),'native',H(R/'TARGET-NATIVE.json'),'outer',H(D/'TARGET-DIRECT-NATIVE.json'))
