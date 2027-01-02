import csv,hashlib,json,pathlib,sys
from fractions import Fraction as F
P=pathlib.Path
ROOT=P('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-common-20270102'); A=P('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-LaneA-actual-20270102'); B=P('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-LaneB-actual-20270102'); R=P('/tmp/Atom10-Sc-Zn-full-spd-Gaussian-root-native-20270102')
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def ok(x,msg): 
 if not x:raise ValueError(msg)
def read(p):return json.loads(p.read_bytes())
def canon(o):return (json.dumps(o,sort_keys=True,separators=(',',':'))+'\n').encode()
for p,l,f in [(A,'A','7671d0f2d284a9e9fb70c95d275d3f3254970bf63ec26b4b6d74a79ccf1b7b2c'),(B,'B','84d327797bfabac22e1bef3bf08ae2fccebdc5ede7366122596e6112c1a3b231')]:
 m=p/'TARGET-FINAL.sha256';ok(H(m)==f,'target final manifest');lines=m.read_text().splitlines();names=[z.split('  ',1)[1] for z in lines];ok(len(names)==74 and len(set(names))==74 and all(H(p/n)==z.split('  ',1)[0] for n,z in zip(names,lines)),'all exact role manifests')
 ok(read(R/l/'TARGET-DISPOSITION.json')['status']=='PASS','native terminal')
rows=read(ROOT/'ROSTER.json');ok(len(rows)==10,'10 roster')
cur=P('/tmp/archive2-final-registry.md'); ok(H(cur)=='325264998a98d0843e1f1a7d6ddc5942ed4a2f1d47902e07835a55ad20c45d12','old upper')
lower=list(csv.DictReader((ROOT/'CURRENT-LOWER.csv').open()));ld={x['instance']:x for x in lower};ok(len(lower)==len(ld)==1868,'all lower registry')
upids={ln.split('|')[1].strip().strip('`') for ln in cur.read_text().splitlines() if ln.startswith('|') and len(ln.split('|'))>=3}
out=[];mh=F(0);same=0
for i,r in enumerate(rows):
 a=read(A/f'ROW-{i}.json');b=read(B/f'ROW-{i}.json');samekeys=('id','N','N_up','N_dn','Z','core','element','source_git','source_sha','section_sha','active_lower','raw_lower')
 ok(all(a[k]==b[k] for k in samekeys) and r['id']==a['id'] and a['id'] not in upids and F(a['active_lower'])==F(ld[a['id']]['physical_lower_exact'])==F(ld[a['id']]['storage_total_lower_exact']) and F(ld[a['id']]['storage_per_physical_factor'])==1,'source/ledger exact')
 both=[]
 for j,(x,y) in enumerate(zip(a['proof']['candidates'],b['proof']['candidates'])):
  ok(x['index']==y['index']==j and F(x['lambda'])==F(y['lambda'])==[F(1,2),F(1),F(2),F(4)][j],'fixed candidate')
  al,ah=map(F,x['interval']);bl,bh=map(F,y['interval']);u,v=F(x['upper']),F(y['upper'])
  hull=max(ah,bh)-min(al,bl);ok(al<=ah<=u and bl<=bh<=v and max(al,bl)<=min(ah,bh) and hull<=F(1,10**8) and u-ah<F(1,10**10) and v-bh<F(1,10**10) and (u*10**10).denominator==(v*10**10).denominator==1,'candidate interval/tick')
  mh=max(mh,hull);same+=u==v
  both.append(dict(index=j,lam=x['lambda'],A_interval=x['interval'],B_interval=y['interval'],A_tick=str(u),B_tick=str(v),common_tick=str(max(u,v)),hull_width=str(hull)))
 ok(len(both)==4,'complete candidates');j=min(range(4),key=lambda k:F(both[k]['common_tick']));u=F(both[j]['common_tick']);ok(F(r['active_lower'])<=u,'valid bracket')
 out.append(dict(id=r['id'],source_git=r['source_git'],source_sha=r['source_sha'],active_lower=r['active_lower'],factor=1,common_upper=str(u),selected_index=j,negative=u<0,candidates=both,A_row_sha=H(A/f'ROW-{i}.json'),B_row_sha=H(B/f'ROW-{i}.json')))
res=dict(status='PASS',cohort='Atom10',count=10,all_negative=all(x['negative'] for x in out),candidate_count=40,equal_ticks=same,max_hull_width=str(mh),rows=out)
P('/tmp/Atom10-crosscomparison.json').write_bytes(canon(res))
old=cur.read_text();append='\n\n## 2027-01-02 — independently certified Sc–Zn atomic first uppers\n\nAll ten literal neutral scalar ccECP continuum atoms, fixed ten-mode normalized spatial polynomial Gaussian determinants, four predeclared dilations; common per-candidate maximum of two independent directed 1e−10 Ha total ticks, followed by minimum across all four validated candidates. These are trial upper energies, not exact ground energies or official record submissions.\n\n| Actual instance | Independent rigorous physical total upper | QMBL raw total upper | Method / reporting scope | Existing certified lower | Proof |\n|---|---:|---:|---|---:|---|\n'
for v in out: append+=f"| {v['id']} | {v['common_upper']} | {v['common_upper']} | Ten-mode s/p/d scalar ccECP Gaussian fixed variational witness; exact independent Gram/ERI/Slater, four dilations | {v['active_lower']} | [Proof](research/certified-Atom10-Sc-Zn-full-spd-Gaussian-first-uppers/RESULT.md) |\n"
P('/tmp/Atom10-final-registry.md').write_bytes(cur.read_bytes()+append.encode())
print('PASS',len(out),same,float(mh),[(x['id'],float(F(x['common_upper'])),x['selected_index']) for x in out])
