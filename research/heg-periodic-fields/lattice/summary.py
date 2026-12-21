"""Collect runs without silently selecting the lower of repeated estimates."""
from pathlib import Path
import json,numpy as np
data=Path('lattice/data')
def read(tag):return json.loads((data/(tag+'.json')).read_text())
def pool(*pairs):
    z=np.array(pairs);return [z[:,0].mean(),np.linalg.norm(z[:,1])/len(z)]
def sub(a,b):return [a[0]-b[0],np.hypot(a[1],b[1])]
def report(f,c):
    return dict(fluid=f,crystal=c,gap=sub(c,f))
def gather():
    out={'bcc':{},'tri':{},'color':{}}
    for r in [60,75,81,82.5,84,90,100,120,140]:
        if 75<r<90:
            rows=[read('window'+str(r))]
            if r in (81,84):rows+=[read('rerun'+str(r))]
            f=pool(*[v['fluid']['walk']['energy']['energy'] for v in rows])
            c=pool(*[v['crystal']['projection']['energy'] for v in rows])
        else:
            f=read('fluid'+str(r))[-1]['walk']['energy']['energy']
            if r in (60,140):f=pool(f,read('window'+str(r))['fluid']['walk']['energy']['energy'])
            c=read('translatecrystal54_'+str(r))['projection']['energy']
            if r==90:c=pool(c,read('translaterepeatcrystal54_90')['projection']['energy'])
        out['bcc'][r]=report(f,c)
    for r in [20,25,27,30,34,37,40]:
        if r<30:
            f=read('lowerfluid64_'+str(r))[-1]['stats']['E']
            c=read('lowercrystal64_'+str(r))[-1]['projection']['energy']
        else:
            f=read('bf64_'+str(r))['steps'][-1]['stats']['E']
            c=read('translatecrystal64_'+str(r))['projection']['energy']
        if r in (27,34):f=pool(f,read('repbf64_'+str(r))['stats']['E'])
        if r==27:c=pool(c,read('repeat27')['projection']['energy'])
        out['tri'][r]=report(f,c)
        if r in (30,37):
            z=read('zigzag64_'+str(r))[-1]['projection']['energy']
            a=pool(c,z);t=read('half64_'+str(r))[-1]['projection']['energy']
            b=read('block64_'+str(r))[-1]['projection']['energy']
            out['color'][r]=dict(stripe=c,zigzag=z,zigMinusStripe=sub(z,c),predicted=a,half=t,residual=sub(t,a),block=b,blockMinusHalf=sub(b,t),blockResidual=sub(b,a))
    for tag,v in out.items():
        for r,q in v.items():print(tag,r,np.round(list(q.values()),3).tolist())
    (data/'summary.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':gather()
