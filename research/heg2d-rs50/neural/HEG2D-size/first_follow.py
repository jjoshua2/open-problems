# SPDX-License-Identifier: Apache-2.0
"""Retrospective first-omitted-shell boundary and independent fourfold angular controls."""
from first_repeat import *
from first_edge import raw
import cell_center,cell_bank as cb
def evaluate_more(name):
    r,x,proposal,_,_=source(name)
    s=r/50
    p=potentials(x)
    a=model('shift',r,0)
    def edge(p,r):
        t,u,c=raw(26,r,13,p[0],p[1],p[-1],8)
        b=t-u-c
        return b[:-1]-b[-1]
    E=edge(model('shift',50,0),50)*np.sqrt(s)
    D=edge(a,r)
    states={}
    P={}
    native=np.load(folder/(name+'_native.npz'))
    for j in ['final',0]:
        tag='shift' if j=='final' else '0_shift'
        states[tag]=native[tag]
        par=model('shift',r,j)
        P[tag]=pressure(par,x[::80])
        for key,v in [('edge',E),('direct',D)]:
            if key=='direct' and r==50:continue
            k=tag+'_'+key
            cand=model('shift',r,j)
            cand[2][:8]+=v-a[2][:8]
            e=1e6*((batch(x,cand)[0]-p)/s**2+p/s)
            states[k]=np.stack([2*logs(x,cand)-proposal,e],1).reshape(24,80,2)
            P[k]=pressure(cand,x[::80])
    v=np.array(json.loads(Path('cell/scan.json').read_text())['tri']['16old']['four']['v'][34:37])*np.sqrt(r/42)
    fn=cell_center.moment(False)
    def harmonic(z):
        A,B=cb.local(False)(z)
        C,D=fn(z)
        return np.column_stack([A[:,30:33]@v,C@v]),np.stack([B[:,:,30:33]@v,D@v],2)
    pieces=[harmonic(z) for z in np.split(x,30)]
    F,G=[np.concatenate(t) for t in zip(*pieces)]
    pts=x[::80][:8]
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    y=(.5+scales[:,None,None,None]*(pts-.5)).reshape(-1,26,2)
    W=2*logs(y,model('shift',r))
    V=harmonic(y)[0]
    for j,key in enumerate(['raw','centered']):
        vv=(W+2*V[:,j]).reshape(-1,8)
        P[key]=(vv[1:]-vv[:1]+52*np.log(scales[1:,None])).max()
        h=1e6/(52*(s*L)**2)*(G[:,:,j]**2).sum(1)
        states[key]=states['shift']+np.stack([2*F[:,j],h],1).reshape(24,80,2)
    np.savez_compressed(folder/(name+'_extra.npz'),**states,pressure=[P[k] for k in states])
def more(name):
    a=dict(np.load(folder/(name+'_extra.npz')))
    ok=result(name)['ok']
    p=a.pop('pressure')
    P=dict(zip(a,p,strict=True))
    out={}
    for k in a:
        if k in ['shift','0_shift']:continue
        h='0_shift' if k.startswith('0_') else 'shift'
        out[k]=cs.compare([a[h],a[k]],{0:1,1:-1},bool(ok and max(P[h],P[k])<0))
    out['center_over_raw']=cs.compare([a['raw'],a['centered']],{0:1,1:-1},bool(ok and max(P['raw'],P['centered'])<0))
    return dict(pressure=P,arms={k:cs.describe(v) for k,v in a.items()},gains=out)
if __name__=='__main__':
    for name in ['repeat','out']:
        evaluate_more(name)
        a=more(name)
        save(name+'_extra',a)
        for k,d in a['gains'].items():print(name,k,np.round(d['value'],4),d['admit'],flush=True)
