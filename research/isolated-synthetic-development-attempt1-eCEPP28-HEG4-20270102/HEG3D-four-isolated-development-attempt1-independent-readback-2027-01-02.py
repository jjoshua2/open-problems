import json,hashlib,re,math,itertools
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=135
h=lambda b:hashlib.sha256(b).hexdigest()
git=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
canon=lambda x:(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n').encode()
J=lambda p:json.loads(p.read_bytes())
R=Path('/tmp/HEG3D-four-isolated-development-root-20270102')
expected=['012054c89b9b5c1879e41bef979faa81a0a765c2222d0d86e33f34a9574e7535','0e0c2a5e6be89731a8f765e1f50886fe3942fdb6a61a671fa4dd3c3e3d262738']
plan=J(R/'PLAN.json')
mpf=lambda x:mp.mpf(F(x).numerator)/F(x).denominator
def checkint(x,iv):
 assert len(iv)==2 and mpf(iv[0])<=x<=mpf(iv[1]),(x,iv)
def norm(v):return sum(i*i for i in v)
def modes(l,n):
 return sorted((v for v in itertools.product(range(-8,9),repeat=3) if (l=='sc' or v[0]%2==v[1]%2==v[2]%2)),key=lambda v:(norm(v),v))[:n]
def hist(v):
 return Counter(norm(tuple(a-b for a,b in zip(x,y))) for x,y in itertools.combinations(v,2))
def energy(n,r,vol,M,H,xi):
 a=(4*mp.pi*n/(3*mpf(vol)))**(mp.mpf(1)/3)*mpf(r)
 return a,2*mp.pi**2*mpf(M)/a**2,-mpf(H)/(mp.pi*mpf(vol)*a),n*xi/(2*a)
for l,ex in zip('AB',expected):
 p=Path('/tmp/HEG3D-four-isolated-development-Lane'+l+'-attempt1-20270102')
 root=R/l; n=J(root/'NATIVE.json'); a=J(p/'AUTH.json'); o=J(p/'OWNERSHIP.json')
 assert h((root/'NATIVE.json').read_bytes())==ex
 for file,key in [('AUTH.json','authorization_sha'),('PRELOCK.sha256','prelock_sha'),('production-inert.py','source_sha'),('harness.py','driver_sha')]: assert h((p/file).read_bytes())==n[key]
 assert h((p/'OWNERSHIP.json').read_bytes())==a['ownership_sha']
 assert h((p/'SOURCE-REVIEW.md').read_bytes())==a['source_review_sha']
 assert h((R/'PLAN.json').read_bytes())==n['plan_sha']
 assert h((p/'EXTRACTION-BINDING.json').read_bytes())==a['extraction_binding_sha']
 assert h((p/'POSTCLAIM-AUDIT.json').read_bytes())==a['audit']
 assert git((p/'CLAIM.md').read_bytes())==a['claim_git']
 allow=dict(x.split('  ',1)[::-1] for x in Path('/tmp/HEG3D-four-isolated-development-allowlist26.sha256').read_text().splitlines());assert len(allow)==26 and all(h((p/k).read_bytes())==v for k,v in allow.items()) and h(Path('/tmp/HEG3D-four-isolated-development-allowlist26.sha256').read_bytes())==a['fixture_manifest_sha']
 manifest=dict(x.split('  ',1)[::-1] for x in (p/'PRELOCK.sha256').read_text().splitlines())
 assert len(manifest)==35 and all(h((p/k).read_bytes())==v for k,v in manifest.items())
 assert set(x.name for x in p.iterdir())==set(manifest)|{'PRELOCK.sha256','AUTH.json'}|({'CONTROL-RESULT.json'} if l=='A' else set())
 for k,v in J(p/'CALIBRATION-PINS.json')['roles'].items():
  b=(p/k).read_bytes();assert (len(b),h(b),git(b))==(v['bytes'],v['sha256'],v['git'])
 for f,v in [('stdout.txt','stdout_sha'),('stderr.txt','stderr_sha'),('MONITOR.jsonl','monitor_sha')]:assert h((root/f).read_bytes())==n[v]
 c=n['clock'];assert all(a[k]==v for k,v in c.items())
 for q in ('ns','mono_ns'):
  assert c['hard_'+q]-c['start_'+q]==60*10**9 and c['combined_hard_'+q]-c['combined_start_'+q]==240*10**9
 assert c['combined_start_ns']<=c['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<min(c['hard_ns'],c['combined_hard_ns'])
 assert c['combined_start_mono_ns']<=c['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_mono_ns']<min(c['hard_mono_ns'],c['combined_hard_mono_ns'])
 samples=[json.loads(x) for x in (root/'MONITOR.jsonl').read_text().splitlines()]
 assert len(samples)==n['samples']>0
 assert all(x['AS']==sum(y[3] for y in x['processes']) and x['RSS']==sum(y[4] for y in x['processes']) for x in samples)
 for f,k in [('AS','peak_AS'),('RSS','peak_RSS'),('owned_bytes','peak_owned')]:assert max(x[f] for x in samples)==n[k]
 assert n['peak_AS']<256*2**20 and n['peak_RSS']<256*2**20 and n['peak_owned']<28*2**20 and n['wait4_HWM']<256*2**20 and n['parent_HWM']<256*2**20 and n['native_cpu_s']<60 and n['remaining_processes']==[] and n['guard_stop'] is None
 print(l,'custody',len(manifest),n['samples'],n['native_exit'],n['peak_AS'],n['peak_RSS'],n['peak_owned'])
 if l=='B':
  assert n['native_exit']==1 and n['result_sha'] is None and not (p/'CONTROL-RESULT.json').exists()
  lines=(p/'FCC54-old.log').read_text().splitlines(); assert len(lines)==30 and all(re.fullmatch(r'\d+ -?\d+',x) for x in lines[1:29]) and re.fullmatch(r'checked 64016001 weighted 413872 time [0-9]+\.[0-9]+',lines[29])
  peer=(p/'FCC54-independent_full.log').read_text().splitlines(); matches=[i for i in range(len(peer)) if peer[i:i+29]==lines[:29]]
  assert len(matches)==1 and peer[matches[0]-1].startswith('counts 64016001 413872 time ') and peer[matches[0]+29:matches[0]+31]==['','STREAM truncated']
  print('B exact trailing footer',repr(lines[-1]),'peer numeric block first line',matches[0]+1)
  continue
 assert n['native_exit']==0 and n['status']=='PASS'
 d=J(p/'CONTROL-RESULT.json');assert canon(d)==(p/'CONTROL-RESULT.json').read_bytes() and h(canon(d))==n['result_sha']
 assert d['deny_latch_controls']==dict(denied_count=6,science_denied_count=0,wrong_reason_rejected=True)
 assert all(k in manifest and v>0 for k,v in d['fixture_reads'].items())
 cs=d['records'][0]['row']['proof']['generic_control_records']; cr=J(p/'CONTROLS.json')['controls']
 assert len(cs)==len(cr)==62
 for x,y in zip(cs,cr):
  assert x['name']==y['name'] and x['status']=='PASS' and y['expected'] in {z['reason'] for z in x['subchecks']}
  assert all(z['status']==('ACCEPT' if z['reason']=='ACCEPT' else 'REJECT') and z['reason'] in ('ACCEPT',y['expected']) for z in x['subchecks'])
 print('A controls',len(cs),sum(len(x['subchecks']) for x in cs),'deny',d['deny_latch_controls'])
 xis={}
 for rec in d['records']:
  w=rec['row']; q=w['proof']; lat=w['lattice']; vol=F(q['volume0'])
  b=(p/('GAMMA-SYNTH-'+lat.upper()+'-main.json')).read_bytes(); t=(p/('GAMMA-SYNTH-'+lat.upper()+'-pin.json')).read_bytes()
  assert b==t and h(b)==rec['source_sha']==rec['pin_sha']==w['source_sha'] and len(b)==rec['source_bytes'] and git(b)==w['source_git']
  assert rec['row_sha']==h(canon(w)) and rec['row_bytes']==len(canon(w))<=131072
  v=modes(lat,120);assert q['occupations']['up']==q['occupations']['dn']==[list(x) for x in v]
  c=hist(v); assert q['spin_pair_histograms']==[sorted([k,n] for k,n in c.items())]*2
  assert q['pair_histogram']==sorted([k,2*n] for k,n in c.items()) and q['pair_count']==14280
  M=2*sum(map(norm,v));H=sum((F(2*n,k) for k,n in c.items()),F());assert M==q['M'] and H==F(q['H'])
  checkint(mp.pi,q['pi_interval'])
  sums=[]
  for kind in ['real','reciprocal']:
   def valid(x):
    if kind=='real':return all(k%2==0 for k in x) if lat=='sc' else sum(x)%2==0
    return lat=='sc' or x[0]%2==x[1]%2==x[2]%2
   c=Counter(norm(v) for v in itertools.product(range(-12,13),repeat=3) if any(v) and valid(v))
   assert q[kind+'_histogram']==sorted([k,n] for k,n in c.items())
   rows=q[kind+'_shells'];assert [x[:2] for x in rows]==q[kind+'_histogram']
   total=mp.mpf(0)
   for z,m,branch,iv in rows:
    x=mp.erfc(mp.sqrt(mp.pi*z/4)) if kind=='real' else mp.exp(-mp.pi*z)
    checkint(x,q['large_scalar_interval'] if branch=='LARGE' else iv)
    total+=m*x/(mp.sqrt(mp.mpf(z)/4) if kind=='real' else mp.pi*mpf(vol)*z)
   checkint(total,q[kind+'_sum_interval']);sums.append(total)
  xi=sum(sums)-2-1/mpf(vol);checkint(xi,q['xi_interval']);xis[lat]=xi
  a,k,e,s=energy(240,w['rs'],vol,M,H,xi)
  for x,key in [(a,'side_interval'),(k,'kinetic_interval'),(e,'exchange_interval'),(s,'self_interval'),(k+e+s,'U_total_interval'),((k+e+s)/240,'U_physical_interval'),(k+e+s,'direct_interval'),(k+e+s,'dilation_interval')]:checkint(x,q[key])
  assert F(w['upper_total'])==F(math.ceil(F(q['U_total_interval'][1])*10**10),10**10) and F(w['upper_physical'])==F(w['upper_total'])/240
  assert F(w['upper_total'])>=F(w['raw_lower']) and w['negative']==(F(w['upper_total'])<0)
  print(lat,'synthetic',M,H,'shell rows',len(q['real_shells']),len(q['reciprocal_shells']),'raw',rec['row_bytes'],'independent high precision checked')
 for cal in d['records'][0]['row']['proof']['calibrations']:
  lat='sc' if '/sc_' in cal['id'] else 'fcc'; f='SC54-HF-CONTRACT.txt' if lat=='sc' else 'FCC54-old.log'
  raw=(p/f).read_bytes(); lines=raw.decode().splitlines();h0=list(map(int,lines[0].split()));ss=[list(map(int,l.split())) for l in (lines[1:] if lat=='sc' else lines[1:-1])]
  assert h(raw)==cal['raw_contract_sha'] and int(cal['norm'])==h0[1] and int(cal['kinetic'])==h0[2] and [[int(i) for i in x] for x in cal['signed_shells']]==ss
  if lat=='sc':
   v=modes(lat,27);c=hist(v);assert h0[2]==2*sum(map(norm,v)) and ss==sorted([z,-2*n] for z,n in c.items())
  H=-sum((F(c,z*h0[1]) for z,c in ss),F()); _,k,e,s=energy(54,1 if lat=='sc' else 2,F(1) if lat=='sc' else F(1,4),F(h0[2],h0[1]),H,xis[lat])
  checkint((k+e+s)/54,cal['interval']); checkint((k+e+s)/54,cal['reference'])
  print('historical',lat,len(ss),'moments and bracket verified')
print('PASS readback; high precision numerical checks are not a fresh rigorous interval proof')
