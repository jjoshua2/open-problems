import json,csv,hashlib,tarfile,sys
from fractions import Fraction as F
from pathlib import Path
p=Path(__file__).resolve().parent; aPath=Path(sys.argv[1]); bPath=Path(sys.argv[2]);H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();S=10**60
if aPath.is_dir():
 raw=(aPath/'RESULT.json').read_bytes();exitA=json.loads((aPath/'ACTUAL-TOOL-EXIT.json').read_bytes())
else:
 assert H(aPath)=='c0c598e225409e06ca80aa1cba2dc8d49ef799c6f970992d4c279e7cf785cfbc'
 with tarfile.open(aPath) as t:raw=t.extractfile('./RESULT.json').read();exitA=json.load(t.extractfile('./ACTUAL-TOOL-EXIT.json'))
assert hashlib.sha256(raw).hexdigest()=='20e59c66b78513c4f7f58c39346facb178a647134e60382f2fd222aa1ab43b15';A=json.loads(raw)
assert H(bPath/'STDOUT.jsonl')=='be08beb235c9897904d39bf2a922c99e8e9ce3f8bfb98c61880ec64298d536ed';bAll=[json.loads(l) for l in (bPath/'STDOUT.jsonl').read_text().splitlines()];B=[q for q in bAll if q.get('event')=='row'];exitB=json.loads((bPath/'ACTUAL-EXIT.json').read_text());assert exitB['status']=='PASS-NATIVE' and exitB['actual_native_exit']==0 and bAll[-1]['status']=='PASS';assert len(A['rows'])==len(B)==18 and A['pass_count']==bAll[-1]['negative_upper_pass']==18
bi={q['id']:q for q in B};out=[];cnt=0
iv=lambda x:[F(int(v),S) for v in x]
def inside(v,x):return iv(x)[0]<=F(v)<=iv(x)[1]
def overlap(a,b):a=list(map(F,a));b=iv(b);return max(a[0],b[0])<=min(a[1],b[1])
for a in A['rows']:
 b=bi[a['id']];q=b['proof'];d=a['detail'];n=a['N'];assert a['source_git']==b['official_git'] and a['basis']==b['basis'] and n==q['N'] and a['R']==q['R'] and a['alpha']==q['alpha'] and F(a['lower_total'])==F(b['lower_total']);assert d['up_sites']==q['up_sites'] and d['down_sites']==q['dn_sites'] and q['projector_ranks']==[n//2,n//2] and q['norm']=='1';assert a['gate'] and b['negative_upper_pass'] and F(a['physical_upper'])==F(q['upper_site']);assert inside(a['upper_exact'],q['bound60'])
 assert inside(d['z'],q['z60']) and inside(d['eta'],q['eta60']) and inside(d['a'],q['a60']) and inside(d['b'],q['b60']);assert overlap(d['A0'],q['nuclear_attraction_diag60']) and overlap(d['J0'],q['J_self60']);assert inside(d['K'],q['kinetic_diag60']);assert len(d['pairs'])==len(q['pair_rows'])==n-1
 for j,(x,y) in enumerate(zip(d['pairs'],q['pair_rows']),1):
  assert x[0]==y['l']==j and x[1]==y['multiplicity']==n-j and F(y['distance'])==j*F(a['R']);assert inside(x[2],y['exp60']) and inside(x[3],y['net60']),(a['id'],j);cnt+=1
 upper=F(a['physical_upper']);stored=upper*n;assert stored==F(a['storage_total_upper']) and stored>=F(q['upper_total']) and stored>=F(a['lower_total'])
 out.append(dict(instance=a['id'],N=n,R=a['R'],basis=a['basis'],official_git=a['source_git'],alpha=a['alpha'],physical_upper= str(upper),storage_upper=str(stored),lower_total=a['lower_total'],A_exact_upper=a['upper_exact'],B_bound60_lo=q['bound60'][0],B_bound60_hi=q['bound60'][1]))
assert cnt==522 and len(out)==18
with (p/'ROWS.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
z={'status':'PASS','rows':18,'all_negative':18,'pair_distance_records':cnt,'all_per_site_directed_12digit_uppers_agree':True,'all_A_exact_upper_inside_B_60digit_enclosure':True,'archive_A_sha':'c0c598e225409e06ca80aa1cba2dc8d49ef799c6f970992d4c279e7cf785cfbc','B_output_sha':H(bPath/'STDOUT.jsonl'),'rows_sha256':H(p/'ROWS.csv')};(p/'CROSSCOMPARE.json').write_text(json.dumps(z,indent=2,sort_keys=True)+'\n');print(z)
