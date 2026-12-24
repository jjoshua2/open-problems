import json,sys,re,numpy as np
c,rows,k=sys.argv[1],sys.argv[2].split(','),sys.argv[3]; b=json.load(open('bars.json'))
for r in rows:
    R=[json.load(open(f'runs/v_{c}_{r}_s{i}.json')) for i in (1,2)]; E=np.array([x['energy_per_site']*1e6 for x in R]); s=np.array([x['sigma_per_site']*1e6 for x in R]); w=1/s**2; e=(E*w).sum()/w.sum(); rh=[float(re.search(r'= ([\d.]+)',[g['detail'] for g in x['gates'] if g['name']=='rhat'][0])[1]) for x in R]; assert all(x['qualified'] for x in R)
    v=b[f'{k}_{r}'][0]*1e6; print(f'| {r} | {E[0]:.2f} ± {s[0]:.2f} | {E[1]:.2f} ± {s[1]:.2f} | {e:.2f} ± {w.sum()**-.5:.2f} | {v:.1f} | {v-e:.1f} | {max(rh):.3f} |')
