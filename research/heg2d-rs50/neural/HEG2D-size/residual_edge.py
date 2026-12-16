# SPDX-License-Identifier: Apache-2.0
"""Exploratory smooth cutoff and boundary quadrature controls."""
from residual_polar import *
def options(n,tri,r):
    q=shells(n,tri)[1]
    p=shape(n,tri,r)[2][np.argmax(shells(n,tri)[3],axis=0)]*n
    g=-strengths(r)['time']*np.exp(-q*q/4)
    terminal=np.arange(len(q))==len(q)-1
    y=q*q/(4*np.pi*14.5/26)
    return dict(raw=g,half=g*(1-.5*terminal),zero=g*(1-terminal),
        total_half=g-.5*(g+p)*terminal,window=g*(1-y**4),smooth=g-(p+g)*y**4,
        soft=g-(p+g)*y**4/2,raised=g*(1-np.maximum(0.,2*y-1)**2))
def calculate(name):
    n,tri,r,_=fetch(name)
    a=dict(np.load(folder/(name+'_shell.npz')))
    v=vectors(n,tri,r,[8])['s8_8'][1]
    z=np.load(root/(name+'_arms.npz'))['s8_8']
    probes={}
    for k,b in options(n,tri,r).items():
        u=v.copy()
        u[12:]=b
        probes[k]=(8,u)
    save(folder/(name+'_edgepress.json'),stress(name,probes))
def evaluate(name):
    n,tri,r,_=fetch(name)
    a=dict(np.load(folder/(name+'_shell.npz')))
    z=np.load(root/(name+'_arms.npz'))['s8_8']
    p=json.loads((folder/(name+'_edgepress.json')).read_text())
    q={k:cost(z,a['f'],a['s8_8'],a['h8'],b) for k,b in options(n,tri,r).items()}
    ok=safety(name)['ok'] and p['raw']<0
    gains={k:compare([q['raw'],v],{0:1,1:-1},ok and p[k]<0) for k,v in q.items() if k!='raw'}
    print(name,[(k,np.round(g['value'],2).tolist(),g['admit']) for k,g in gains.items()],flush=True)
    return dict(gains=gains,arms={k:describe(v) for k,v in q.items()})
if __name__=='__main__':
    for name in sys.argv[1:] or polar:
        calculate(name)
        save(folder/(name+'_edge.json'),evaluate(name))
