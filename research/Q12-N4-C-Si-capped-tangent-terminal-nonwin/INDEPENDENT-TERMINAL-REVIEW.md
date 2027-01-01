# Q12 N4 C/Si independent terminal receipt audit

FINAL NONWIN. Native outcomes: Lane A generic capacity NONADMISSION; Lane B full exact frozen individual proof, both material gates fail even before independent common-minimum gate restriction. No second numerical target proof, no retry, no registration.

Lane A exact stage A contains nine allowed generic-only files; all seven prelock member hashes match, auth/prelock/source and native stdout/stderr hashes independently rederived. Source c70a995aaae37fe1df32a406e2dd289f2ceffb91b755b65ee31f2a41faa5755f, AUTH45837cc1c6cb3a1b6038fc15d6a2c5f810aba64c836615852eb1f941f73a3c68, PRELOCK45f159947e155d633dbd64c73b405a4f2fe31a398e71b3780e9f28e915e306d1, root native receipt0d5c791b34a9ead8d9f8a2657547d4140d8358760e539f2e7573e5a04b872ef2. Native1 11.6005782s elapsed, 11.585764s CPU, RSS47612KiB, original epoch/mono before hard900s. 8 events (22 control results, four pilot screens, two complete pilot writers, measurements; no generic terminal PASS) with exact measured forecast149824292709ns<900s but evidence projected70138814 bytes >56MiB (58720256) and >64MiB hard scratch. Stderr Reject: capacity nonadmission at exact source line347, independently rederived forecast from actual prep/gate/writer maxima. No TARGET-AUTH, PRELOCK-TARGET or any physical output. Correct fail-closed; not time or memory failure. Original native nonadmission stays immutable.

Lane B all manifest exact hashes independently verified: PRELOCK-GENERIC15 roles f7881a92e7aed1e1dd2c22b32c3950c3c86612410774077b4402d3e095108a95; GENERIC-FINAL23 roles183646013aa9803c920d3cd91d78003e3d6c6abb7866ba496a81a6e1b360da9e; PRELOCK-TARGET25 roles61e321c1fcdf97a9098aaa458bd990939484999b4d1a626c737191685fdb497d. Exact checker22313af92fb7335f8cdacce8591ee72fccff7da80a366e75ea52abc4e86fad7a and radial kernel1d9cd524854c77a0137b47c405dba9caf5a7d23878276e68e97c82854417a028, exact AUTH-generic688a851d2cb59c5971c008142fa30add20c75aa1c7f04ce9ed4b8f00f246bcd9 and AUTH-target af749061983178d5308127eb9cf523b4692c893bbfca1845ff639bb517e95b93, root native generic06e29e3327a85670f777745f3e71f63007f1897a34ef2c485b4fef228ed6e5f5 and target a51c9948a42bddb44084b7ae0b32c4d571daf402c3a189dcd3b650f06adae76f. Both native0 and empty stdout/stderr exact digests, original common start1798845204915903410 hard1798846104915903410 and monotonic counterparts, generic51.6264s wall, target282.6706s, aggregate actual CPU332.142935s <900, RSS maxima29184/31988KiB <256MiB. Actual stage17130627 bytes<56MiB, no guard stop. Generic forecast from exact native prep/gate/writer maxima rederived, raw pilot byte/SHA matches; projected47445873<56MiB. Target receipt complete SHA6b5d2fa280c6064079efa42b684d72c90b21cca2ee2781875fab590dd11c035d. Root actual prior source/prelock/original auth binds both.

Independent read-only receipt arithmetic (not executing checker/radial code, no reassembly of target potential): all seven selected proof file SHA links, full cell descriptor SHA links, each exact 6200 cells with total radial length40, all 6200 selected pivot endpoint pairs / 6199 offdiagonals /6200 diagonals. Recalculated selected minK from frozen affine endpoints, exact interval LDL recurrence using Fraction quotient corners and exact integer square domain, every pivot signs/nonzero, negative counts/min pivot, full selected rolling digest and accepted historical selected screen match. All 205 screens incl selected, deterministic bisection exact lower/upper/midpoint sequence, final adjacent tick, selected acceptance and strict tail below common rational. No new function evaluations or physical target run. This verifies frozen signed proof consistency, not independent verification of new potential/curvature arithmetic since A never evaluated targets.

| atom | gate | selected Ha | negative count | screens incl readback |
|---|---|---:|---:|---:|
|C|s0|−92491/50000|0|30|
|C|p0|−1543883/1000000|0|29|
|C|s1|−1117393/1000000|1|29|
|Si|s0|−1300483/1000000|0|30|
|Si|p0|−996907/1000000|0|29|
|Si|d0|−367953/500000|0|29|
|Si|s1|−754351/1000000|1|29|

Exact independent summary arithmetic from frozen gates: C E1=−92491/50000, E2=−1543883/1000000, K=−3393703/500000, reserve1/10, B-only H lower −3343703/500000 (−6.687406) Ha vs current −410355851060170676918626861/62041016167889688750000000; gain −4537612707071834966255639/62041016167889688750000000≈−.0731389165966 Ha (FAIL). Si E1=−1300483/1000000, E2=−996907/1000000, K=−229739/50000, reserve1/15, B-only H lower −679217/150000 (−4.528113333333…) Ha vs current −3065924279223339885993675209/686114273903120756400000000; gain −40878912627699919337916791/686114273903120756400000000≈−.0595803267510 Ha (FAIL). Current active pinned CSV e62e795968c0c28c730a4c78d1324512d4bb8c86 exact proof ATOM-SCALAR-ECP-SCREEN factor1 for both, no lower update. Gate≥+.05 each absent. Under locked design cross-lane common gate each is MIN(A,B) independently; E1/E2/K monotone coordinatewise, so any A replay, however tight, can only preserve or weaken B-alone endpoints. With B fixed both already below incumbent, another A resource/transport retry cannot possibly achieve current material gate. Distinct stronger method could be investigated only under fresh separate design; no evidence of impossibility of better true energy or other t/cutoff, no retry or tuning this claim. Archive original failures and B single-lane proof only, no two-lane proof, partial registry or actual new bound qualified.

Read-only exact receipt verifier source (native0 receipt verification only; no original checker import):
```sh
python3 - <<'PY'
from pathlib import Path
from fractions import Fraction as F
import json,hashlib,math
S=10**40
def J(p):return json.load(open(p))
def H(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def G(p):
 b=Path(p).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def manifest(root,p):
 a=set()
 for line in (root/p).read_text().splitlines():
  h,f=line.split('  ');assert f not in a and H(root/f)==h;a.add(f)
 return len(a)
A=Path('A');Ar=Path('A-root')
B=Path('B');Br=Path('B-root')
assert manifest(A,'GENERIC-PRELOCK.sha256')==7
a=J(Ar/'GENERIC-ROOT-NATIVE.json');aa=J(A/'GENERIC-AUTH.json')
assert a['actual_native_exit']==1 and a['auth_sha']==H(A/'GENERIC-AUTH.json') and a['prelock_sha']==H(A/'GENERIC-PRELOCK.sha256') and a['source_sha']==H(A/'checker.py') and a['stdout_sha256']==H(Ar/'GENERIC.stdout') and a['stderr_sha256']==H(Ar/'GENERIC.stderr')
assert a['start_ns']==aa['start_ns'] and a['end_ns']<aa['hard_ns'] and a['end_mono_ns']<aa['start_mono_ns']+900*10**9 and a['max_rss_kib']<256*1024
assert not (A/'TARGET-AUTH.json').exists() and not (A/'TARGET-PRELOCK.sha256').exists() and len(list(A.iterdir()))==9
r=[json.loads(l) for l in (Ar/'GENERIC.stdout').read_text().splitlines()]
assert [x['event'] for x in r]==['controls','pilot_screen','pilot_screen','pilot','pilot_screen','pilot_screen','pilot','measurements']
m=r[-1];p=max(m['prep_ns']);g=max(m['gate_ns']);w=max(m['writer_ns']);f=m['elapsed_ns']+(3*(2*p+210*g+9*w)+1)//2+60*10**9
assert f==m['forecast_ns']<900*10**9 and m['projected_bytes']>=56*2**20 and 'Reject: capacity nonadmission' in (Ar/'GENERIC.stderr').read_text()
print('A',H(Ar/'GENERIC-ROOT-NATIVE.json'),m['forecast_ns'],m['projected_bytes'],len(r),len(r[0]['rows']))
for pre in ['PRELOCK-GENERIC.sha256','GENERIC-FINAL.sha256','PRELOCK-TARGET.sha256']:print(pre,manifest(B,pre),H(B/pre))
b=J(Br/'GENERIC-ROOT-NATIVE.json');ba=J(B/'AUTH-GENERIC.json');t=J(Br/'TARGET-ROOT-NATIVE.json');ta=J(B/'AUTH-TARGET.json')
for q,au,auth,pf,ph in [(b,ba,'AUTH-GENERIC.json','PRELOCK-GENERIC.sha256','GENERIC'),(t,ta,'AUTH-TARGET.json','PRELOCK-TARGET.sha256','TARGET')]:
 assert q['actual_native_exit']==0 and q['guard_stop'] is None and q['auth_sha']==H(B/auth) and q['prelock_sha']==H(B/pf) and q['source_sha']==H(B/'checker.py')
 assert q['stdout_sha256']==H(Br/(ph+'.stdout')) and q['stderr_sha256']==H(Br/(ph+'.stderr')) and q['end_ns']<au['hard_ns'] and q['end_mono_ns']<au['hard_mono_ns'] and q['max_rss_kib']<256*1024
assert ta['start_ns']==ba['start_ns'] and ta['hard_ns']==ba['hard_ns'] and ta['start_mono_ns']==ba['start_mono_ns'] and ta['hard_mono_ns']==ba['hard_mono_ns']
assert t['aggregate_actual_cpu_s']<900 and sum(p.stat().st_size for p in B.iterdir())<56*2**20
assert ta['generic_final_sha']==H(B/'GENERIC-FINAL.sha256') and ta['generic_review_sha']==H(B/'GENERIC-REVIEW.md') and ta['kernel_sha']==H(B/'radialB.py')
gg=J(B/'GENERIC.json');assert gg['pilot_sha']==H(B/'GENERIC-PILOT.json') and gg['predicted_ns']==2*max(gg['prep_ns'])+210*gg['gate_ns']+14*gg['writer_ns'] and gg['projected_bytes']<56*2**20
print('B clocks',H(Br/'GENERIC-ROOT-NATIVE.json'),H(Br/'TARGET-ROOT-NATIVE.json'),H(B/'TARGET.json'),t['aggregate_actual_cpu_s'],sum(p.stat().st_size for p in B.iterdir()))
z=J(B/'TARGET.json');nn=0
for row in z['rows']:
 e=row['element'];cells=J(B/(e+'-CELLS.json'));assert H(B/(e+'-CELLS.json'))==row['cells_sha']
 T=F(row['tail_common']);assert T==F(-4,40)-F(3,F(row['t']))-F(1,10**20) and F(cells['tail_common'])==T
 for key,g in row['gates'].items():
  f=B/(e+'-'+key+'.json');assert H(f)==g['proofsha'];o=J(f);sp=o['selected_proof'];ss=o['screens'];sel=F(o['selected']);assert sel==F(g['selected'])==F(sp['E'])<T and sp['rank']==g['rank']
  assert sp['accepted'] and sp['status']=='certified' and sp['count']<=g['rank'] and len(sp['diag'])==len(sp['selected_pivots'])==sp['cells_processed']==sp['pivots']==6200 and len(sp['off'])==6199
  cc=cells['cells'][str(g['l'])];assert len(cc)==6200 and sum(F(h) for h,l,r in cc)==40
  mk=min((F(9*S,2*F(h)**2).__floor__()+min(l,r)-int(sel*S)) for h,l,r in cc);assert str(mk)==sp['minK'] and mk>0
  piv=sp['selected_pivots'];di=sp['diag'];off=sp['off'];assert piv[0]==di[0]
  for i,pv in enumerate(piv):
   assert pv[0]<=pv[1] and pv[0]*pv[1]>0
   if i:
    a,b=off[i-1];lo=0 if a<=0<=b else min(a*a,b*b)//S;hi=-(-max(a*a,b*b)//S)
    vals=[F(n*S,d) for n in [lo,hi] for d in piv[i-1]]
    ql=min(vals).__floor__();qh=max(vals).__ceil__()
    assert pv==[di[i][0]-qh,di[i][1]-ql]
  assert sum(p[1]<0 for p in piv)==sp['count'] and min(min(abs(a),abs(b)) for a,b in piv)==int(sp['minpivot'])
  h=hashlib.sha256(''.join('%d,%d\n'%tuple(p) for p in piv).encode()).hexdigest();assert h==sp['digest'] and any(F(v['E'])==sel and v['digest']==h and v['accepted'] for v in ss)
  lo=-100*10**6;hi=((T-F(1,10**6))*10**6).__floor__()
  assert F(ss[0]['E'])==F(lo,10**6) and ss[0]['accepted'] and F(ss[1]['E'])==F(hi,10**6)
  assert not ss[1]['accepted'] and not o['cap_limited']
  for v in ss[2:]:
   q=(lo+hi)//2;assert F(v['E'])==F(q,10**6)
   if v['accepted']:lo=q
   else:hi=q
  assert hi-lo==1 and F(lo,10**6)==sel and len(ss)+1<=30
  nn+=len(ss)+1
  print(e,key,str(sel),sp['count'],len(ss)+1,sp['digest'])
 E1=min(F(g['selected']) for k,g in row['gates'].items() if k!='s1');E2=max(E1,min(F(g['selected']) for k,g in row['gates'].items() if k!='s0'))
 K=2*(E1+E2);R=F(2,5*F(row['t']));assert F(row['E1'])==E1 and F(row['E2'])==E2 and F(row['K'])==K and F(row['reserve'])==R and F(row['lower'])==K+R
 old={'C':F(-410355851060170676918626861,62041016167889688750000000),'Si':F(-3065924279223339885993675209,686114273903120756400000000)}[e]
 gain=K+R-old
 print('comparison',e,str(K+R),str(old),str(gain),float(gain),gain>=F(1,20))
print('screen count',nn)
PY
```
