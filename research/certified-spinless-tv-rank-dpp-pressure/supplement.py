# Extra baseline audit: exact dimer cover for square, atom+kinetic and component ablation.
# Reuse definitions only; no rerunning expensive exact interacting spectra.
from pathlib import Path
exec(Path('verify.py').read_text().split('out=[]\nfor d,V in MU:')[0])
R=json.load(open('rows.json'))
def atom_ring(N,V,T):
 z=I(0);w=exp(-F(V,T))
 for first in [0,1]:
  a={(first,first):I(1)}
  for i in range(1,N):
   b={}
   for (k,j),v in a.items():
    for occ in [0,1]:
     if k+occ>N//2:continue
     q=(k+occ,occ)
     b[q]=b.get(q,I(0))+v*(w if j and occ else 1)
   a=b
  z+=sum(v*(w if first and j else 1)for (k,j),v in a.items()if k==N//2)
 return (-T*log(z)/N).lower()
def atom_cover(d,V,T,sh):
 X,E=local(sh,True);m=len(X);N=geom(d)[0]*geom(d)[1];p=[I(0)]*(m+1)
 for mask in range(1<<m):
  u=sum(w for i,j,w in E if mask>>i&1 and mask>>j&1)
  p[mask.bit_count()]+=exp(-F(V,T)*u)
 return (-T*log(coef([p]*(N//m),N//2)[N//2])/N).lower()
def dimer_cover(d,V,T):
 N=geom(d)[0]*geom(d)[1];w=2*d;z=[exp(-F(V*w,4*T)),exp(F(V*w,4*T))*(exp(F(w,T))+exp(-F(w,T))),exp(-F(V*w,4*T))]
 return (F(V*d,4)-T*log(coef([z]*(N//2),N//2)[N//2])/N).lower()
for r in R:
 d,V,T=r['d'],r['V'],r['T'];atom=(atom_ring(32,V,T)if d==1 else max(atom_cover(d,V,T,sh)for sh in shapes(d)))+L[d][0]
 extra=max(atom,dimer_cover(d,V,T));r['extra']=str(floorgrid(extra));r['atomic_kinetic']=str(floorgrid(atom));r['exact_matching_quantum']=str(floorgrid(dimer_cover(d,V,T)))
 r['old']=str(max(F(r['old']),floorgrid(extra)));r['new']=str(max(F(r['new']),F(r['old'])))
 r['without_rank']=str(max(F(r['old']),*map(F,r['GTcirc']),*map(F,r['quantum_lower'])))
 r['cdf_same_ref_strict']=all(F(b)>F(a)for a,b in zip(r['GC_upper_formula'],r['GTcorrected']))
 check(F(r['old'])<=F(r['new'])<=F(r['upper']))
final=[]
for r in R:
 d,V,T=r['d'],r['V'],F(r['T']);old=F(r['old']);new=F(r['new']);norank=F(r['without_rank'])
 for rr in R:
  t=F(rr['T'])
  if rr['d']!=d or rr['V']!=V or t<=T:continue
  a=T/t;old=max(old,(1-a)*L[d][V]+a*F(rr['old']));new=max(new,(1-a)*L[d][V]+a*F(rr['new']));norank=max(norank,(1-a)*L[d][V]+a*F(rr['without_rank']))
 check(old<=new<=F(r['upper']) and old<=norank<=new)
 z=dict(d=d,V=V,T=str(T),old=str(floorgrid(old)),new=str(floorgrid(new)),upper=r['upper'],gain=str(floorgrid(new)-floorgrid(old)),rank_ablation_gain=str(floorgrid(new)-floorgrid(norank)),strict=floorgrid(new)>floorgrid(old))
 final.append(z);print(z,flush=True)
Path('supplement_rows.json').write_text(json.dumps(R,indent=2)+'\n');Path('final_composite.json').write_text(json.dumps(final,indent=2)+'\n')
print('PASS',sum(z['strict'] for z in final),'of',len(final),'rank stronger',sum(F(z['rank_ablation_gain'])>0 for z in final),'all rank direct',all(r['cdf_same_ref_strict']for r in R),flush=True)
