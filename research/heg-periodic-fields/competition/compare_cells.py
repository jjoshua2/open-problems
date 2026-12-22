"""Energy differences. Each twist is compared at fixed geometry, particle number and Hamiltonian.
Only average over the two specified 128 twists. No extrapolation or error for twist integration."""
from pathlib import Path
import json
from math import hypot
dst=Path('competition/data')
def get(tag):return json.loads((dst/(tag+'.json')).read_text())
def combine(a,b,f=1.,g=-1.):return [f*a[0]+g*b[0],hypot(f*a[1],g*b[1])]
def row(key,r):
    n=64 if key=='64' else 128
    def read(name):
        k="L"+name+key[-1] if n==128 else name+'32'
        return get(('move' if name in ('WCfm','stripe') else 'trend')+k)['rows'][str(r)]['E']
    d={name:read(name) for name in (['PM','FM','WCfm'] if n==128 else ['PM','split','quarter','half','nematic','FM','stripe','WCfm'])}
    for a,b in [('PM','FM'),('FM','WCfm'),('PM','WCfm')]+([('stripe','WCfm')] if n==64 else []):
        d[a+' minus '+b]=combine(d[a],d[b])
    return d
def main():
    report={}
    for r in range(30,34):
        a,x,y=[row(k,r) for k in ['64','128t0','128t1']]
        m={k:combine(x[k],y[k],.5,.5) for k in x}
        report[r]=dict(small=a,t10=x,t11=y,mean=m)
        for k,u in report[r].items():
            print(r,k,' '.join(f'{v[0]:.3f}({v[1]:.3f})' for v in [u[w] for w in ['PM','FM','WCfm','PM minus FM','FM minus WCfm']]))
    (dst/'race.json').write_text(json.dumps(report,indent=1)+'\n')
if __name__=='__main__':main()
