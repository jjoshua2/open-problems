import math, json
rows=[("rs50",1.738,.569,1.399,.357),("rs46",2.614,.871,1.493,.450),("rs50 long",2.000,.880,1.155,.445)]
out=[]
for name,g91,s91,g10,s10 in rows:
    d=g91-g10; se_ind=math.hypot(s91,s10)
    # corr needed for 2sigma: var_d=(d/2)^2 = s91^2+s10^2-2 rho s91 s10
    rho=(s91**2+s10**2-(d/2)**2)/(2*s91*s10)
    mult=(se_ind/(d/2))**2 if d>0 else None
    out.append(dict(cell=name,diff=d,se_indep=se_ind,z=d/se_ind,rho_needed_2sigma=rho,sample_multiplier_indep=mult))
    print(name, f"diff={d:.3f} se_ind={se_ind:.3f} z={d/se_ind:.2f} rho_needed={rho:.3f} mult={mult:.1f}")
# direct reported .374+-.531 over primary
d,s=.374,.531; print("direct primary diff",d,s,"z",d/s,"mult to 2sigma",(s/(d/2))**2)
# pooled rs50+rs46 independent diffs (different densities, descriptive)
ws=[1/o['se_indep']**2 for o in out[:2]]; ds=[o['diff'] for o in out[:2]]
pool=sum(w*d for w,d in zip(ws,ds))/sum(ws); pse=math.sqrt(1/sum(ws))
print("pooled rs50+46 diff",pool,pse,pool/pse)
json.dump(out,open("/home/hatch/workspace/qmbl-o18-refit/results.json","w"),indent=1)
