from pathlib import Path
from fractions import Fraction as F
import json,hashlib
p=Path('/tmp');d=[p/f'WeightedAF16-Lane{l}-actual-20270102'for l in 'AB']
def H(b):return hashlib.sha256(b).hexdigest()
out=[]
for i in range(16):
 a,b=[json.loads((q/f'ROW-{i}.json').read_text()) for q in d]
 assert set(a)==set(b)and all(a[k]==b[k]for k in a if k!='proof')
 pa,pb=a['proof'],b['proof'];assert all(pa[k]==pb[k]for k in set(pa)&set(pb)if k!='degree')
 assert pa['degree']==[[j,v]for j,v in enumerate(pb['degree'])]
 assert a['factor']==4*a['N'] and F(a['raw_lower'])==F(a['active_lower'])*a['factor']
 up=max(F(a['upper_physical']),F(a['upper_raw'])/a['factor'])
 n=up*10**12;ceil=F(-((-n.numerator)//n.denominator),10**12)
 assert F(a['safe_upper'])==ceil and F(a['active_lower'])<=ceil<F(-3,8)
 assert F(a['c'])<=F(a['w'])==1 and F(a['class_floor'])==F(-3,8) and a['strict'] is True
 t=F(10,7)*(F(-3,8)-ceil);assert F(a['sufficient_T'])==t and 0<F(a['fixed_T'])<=t
 for q in d:
  summary=json.loads((q/'TARGET.json').read_bytes())['rows'][i]
  assert H((q/f'ROW-{i}.json').read_bytes())==summary['row_sha'] and summary['id']==a['id'] and summary['fixed_T']==a['fixed_T']
 out.append({**{k:a[k]for k in a if k!='proof'},'row_sha':[H((q/f'ROW-{i}.json').read_bytes())for q in d],'joint_graph':{k:pa[k]for k in ('coords','nn','nnn','matching','tetrahedra')}})
res=p/'WeightedAF16-crosscomparison.json';res.write_text(json.dumps({'status':'PASS','new_physical_rows':16,'energy_coverage_delta':0,'rows':out},sort_keys=True,indent=2)+'\n');print(H(res.read_bytes()))
prior=p/'Shastry-schmidt-physical-final.md';assert H(prior.read_bytes())=='735a12a63904ea40bd7bee6dbdb58a422952119bd157972673f51edacf6918e8'
suf='\n\n## January 2, 2027 · Exact weighted AF spin-half two-producible spectral floor and 16 finite Gibbs witnesses\n\n[Exact analytic and independently audited proof](research/certified-WeightedAF16-Schmidt-covariance-finite-Gibbs/RESULT.md). For symmetric nonnegative weighted adjacency A/2 >= -cI, w=max edge weight>0, arbitrary two-producible class energy/site >= -3w/8 for c<=w, otherwise -c/4-w²/[8(2c-w)]. A full weight-w perfect matching attains the first branch. All 16 literal finite graphs here have c<=w=1, prior certified U strictly below -3/8 and exact full finite zero-field Gibbs sufficient thresholds T=(10/7)(-3/8-U_safe). Eight Heisenberg chain rows already have stronger ground GME; the new claim there is finite-temperature depth≥3 only. No energy interval, coverage, transition temperature or bulk phase claim.\n\n| Instance | Safe prior physical upper (J/site) | Exact sufficient kBT/J | Rounded conservative threshold |\n|---|---:|---:|---:|\n'
for a in out:
 suf+=f"| {a['id']} | {a['safe_upper']} | {a['sufficient_T']} | {float(F(a['fixed_T'])):.4f} |\n"
s=p/'WeightedAF16-physical-final.md';s.write_bytes(prior.read_bytes()+suf.encode());print(H(s.read_bytes()))
