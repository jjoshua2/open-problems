import json,re,glob,os
b=json.load(open('bars.json')); B={}
for k,v in b.items():
    n,_,u,d,r=k[4:].split('_'); B[(int(u),int(d),r)]=v
rows={}
import numpy as np
for f in sorted(glob.glob('runs/s_*.log')):
    nm=os.path.basename(f)[2:-4]; p=f'runs/{nm}.npz'
    if not os.path.exists(p): continue
    z=np.load(p); key=(int(z['nu']),int(z['nd']),f"{float(z['rs']):g}"); L=[l for l in open(f) if 'samples E' in l]
    if not L or key not in B: continue
    m=re.search(r'(\d+) samples E (\S+) \+- (\S+).*Klap-Kgrad (\S+) \+- (\S+)',L[-1]); E,s=float(m[2]),float(m[3]); t=[x*1e6 for x in B[key]]; rows[nm]=f"{nm:10s} {key[0]}:{key[1]} rs {key[2]:>3s} E {E:.2f}({s:.2f}) bar {t[0]:.1f}({t[1]:.1f}) DMC {t[2]:.1f} below bar {t[0]-E:.1f} share of gap {(t[0]-E)/(t[0]-t[2]):.2f} K {m[4]}({m[5]})"
    for g in sorted(glob.glob(f'runs/v_*.json')):
        c=json.load(open(g)); 
        if nm[0]=='h' and c.get('note') and os.path.basename(g)[2:].startswith(nm[1:]+'_s'): rows[nm]+=f"\n     {os.path.basename(g)} {c['energy_per_site']*1e6:.2f}({c['sigma_per_site']*1e6:.2f}) {c['status']} qualified {c['qualified']}"
print('\n'.join(rows.values()))
