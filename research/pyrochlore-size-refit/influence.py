"""Off-node replay on each fresh test's most influential history contrast."""
import numpy as np,json
from replay import replay
out={}
for n in (96,108):
    W=np.load('ablation%d.npz'%n)['coefficients'][:,4:6]
    for k in (1,2):
        key=f'confirm{k}-{n}'
        raw=np.load(key+'.npz')['xy'].reshape(-1,52)
        x,y=raw[:,:25]@W,raw[:,25:50]@W
        h=x*y-x*x*((x*y).sum(0)/(x*x).sum(0))
        a=(h/(x*x).mean(0))/n
        d=a[:,0]-a[:,1]
        i=int(np.argmax(abs(d)))
        out[key]=dict(index=i,influence=d[i]/len(d),fraction=d[i]**2/(d@d),
            replays=[replay(n,key,[dict(row=i)],line) for line in range(2)])
        print(key,i,d[i]/len(d),max(max(r['basis'],r['action']) for replayed in out[key]['replays'] for r in replayed),flush=True)
json.dump(out,open('influence.json','w'),indent=1)
