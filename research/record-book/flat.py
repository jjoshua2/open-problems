"""Flatten the record book to one row per published energy."""
import sys, json, math, collections, pickle

from load import *
ins=load()
out=[]
for i in ins:
    p=i['params'] or {}
    for r in i['rows']:
        out.append(dict(id=i['instance_id'],model=i['model'],lattice=i['lattice'],N=i['n_sites'],bc=i.get('boundary'),
            params=p, E=r['energy'],s=r.get('sigma'),var=r.get('energy_variance'),vs=r.get('v_score'),dof=r.get('dof'),einf=r.get('einf'),
            bt=r['bound_type'],method=r['method'],ansatz=r.get('ansatz'),detail=r.get('method_detail'),fam=r['family'],ref=r['reference'],
            flag=(r.get('defect') or {}).get('flag'),div=i['per_site_divisor'],compute=r.get('compute'),sampled=r.get('sampled'),base=r.get('baseline')))
pickle.dump(out,open('data/flat.pkl','wb'))
print(len(out))
c=collections.Counter(o['flag'] for o in out); print(c)
print(collections.Counter(i['per_site_divisor'] for i in ins).most_common(5), collections.Counter(i['per_site_label'] for i in ins))
