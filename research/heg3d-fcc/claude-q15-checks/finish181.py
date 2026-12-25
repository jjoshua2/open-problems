# writes entry texts for every row with its runs done, the summary table and the log table
import json,re,os,subprocess,sys,glob,shutil,numpy as np
from collections import Counter
C='f7da9d09c184f9a1f44e7c1eeadcf78ae01a6bea'; b=json.load(open('bars.json')); T=[];S=[];W=Counter();nr=0;zs=[]
for r in '30 40 50 60 70 80 100'.split():
    F=sorted(glob.glob(f'runs/v_181p_{r}_s[123].json')); R=[json.load(open(f)) for f in F]
    if len(R)<2: print('waiting',r,len(R)); continue
    if not all(x['qualified'] for x in R): print('NOT QUALIFIED',r); continue
    print(subprocess.run([sys.executable,'mkentry3.py','181p','181:0',r,C],capture_output=True,text=True,check=True).stdout.strip())
    E=np.array([x['energy_per_site']*1e6 for x in R]); s=np.array([x['sigma_per_site']*1e6 for x in R]); w=1/s**2; e=(E*w).sum()/w.sum(); se=w.sum()**-.5; bar=b[f'fcc_181_P_181_0_{r}']; v=bar[0]*1e6
    rh=[float(re.search(r'= ([\d.]+)',[g['detail'] for g in x['gates'] if g['name']=='rhat'][0])[1]) for x in R]; nr+=len(R)
    for x in R: W.update(g['name'] for g in x['gates']+x['physics_gates'] if g.get('status')=='warn')
    zs.append((r,round(float(max(abs(E[i]-E[j])/np.hypot(s[i],s[j]) for i in range(len(R)) for j in range(i))),2)))
    T.append(f'| {r} | {E[0]:.2f} ± {s[0]:.2f} | {E[1]:.2f} ± {s[1]:.2f} | {e:.2f} ± {se:.2f} | {v:.1f} | {v-e:.1f} | {max(rh):.3f} |')
    md=open(glob.glob(f'out/submissions/HEG3D/fcc_181_P_181_0_{r}/*/metadata.yaml')[0]).read(); g=lambda k:re.search(k+r': "?([^"\n]+)',md)[1]
    S.append(f"| fcc_181_P_181_0_{r} | {g('energy_per_site')}({round(float(g('sigma_per_site'))*1e8)}) | {bar[0]:.7f}({round(bar[1]*1e7)}) | {v-e:.1f} | {g('checkpoint_sha256')} |")
open('out/table-log.md','w').write('\n'.join(T)+f'\n\nwarnings {dict(W)} in {nr} runs; largest pair difference {zs}\n'); open('out/table-summary.md','w').write('\n'.join(S)+'\n'); print(open('out/table-log.md').read(),open('out/table-summary.md').read())
