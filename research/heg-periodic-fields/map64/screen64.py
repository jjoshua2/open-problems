# SPDX-License-Identifier: Apache-2.0
"""Previously observed Local bank to three frozen targets, same nodes."""
import resource
import time
from mapstate import Mapped,rotate,change,eq,np,source,read,sha,OUT
from targetfit import K
from paths import compact
from stats31 import ratio_rows,summarize,pool

ARMS=('transfer','local')


def differences(obs):
    f={k:{k:1} for k in obs}
    f.update(gainTransfer=dict(core=1,transfer=-1),gainLocal=dict(core=1,local=-1),
             advantage=dict(transfer=1,local=-1))
    return f


def one(p,t,seen):
    tick=time.monotonic()
    X,y,info=source('local',p,t,2,seen)
    states={a:Mapped(p,t,a) for a in ARMS}
    core=states['local'].shared
    rotation={s.arm:rotate(s,X[:8,0]) for s in [core,*states.values()]} if not t else {}
    for row in rotation.values():
        assert max(row['maxLogTVgrad'])<1.e-5,row
    terms=[]
    for i,x in enumerate(X):
        a=core.old.delta(x,'local')
        b=a+change(core.combo,x,core.dw,core.offset)
        zs=[a,b]+[b+change(s.combo,x,s.dw,s.offset) for s in states.values()]
        terms.append(np.stack([np.c_[z[:,0],K*(z[:,2:]**2).sum(1)] for z in zs],axis=1))
    w,e=y[:,:,0],y[:,:,1]
    z=np.array(terms)
    obs=dict(source=ratio_rows(e,w))
    for j,k in enumerate(('shared','core',*ARMS)):
        obs[k]=ratio_rows(e+z[:,:,j,1],w*np.exp(2*z[:,:,j,0]))
    forms=differences(obs)
    forms.update(coreGain=dict(shared=1,core=-1))
    d=summarize(obs,forms)
    eq(d['stats']['source']['value'],info['energy'])
    wt=d['weights']
    ratios={k:v['ESS']/wt['source']['ESS'] for k,v in wt.items()}
    d.update(src=info,model=core.digest,rotation=rotation,ratios=ratios,
             overlap={k:bool(ratios[k]>=.5 and wt[k]['maxRelative']<100) for k in wt},
             seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss)
    print(p,t,d['stats']['gainTransfer']['value'],d['stats']['gainLocal']['value'],ratios,round(d['seconds'],1))
    return d


if __name__=='__main__':
    seen=set()
    for p in 'GC':
        for a in read(OUT/f'fit{p}.json')['sources']:
            assert seen.isdisjoint(a['ids'])
            seen.update(a['ids'])
    d={(0,p,t):one(p,t,seen) for p in 'GC' for t in (0,1)}
    report=pool(d,list(d[0,'G',0]['forms']))
    passed={k:all(r['overlap'][k] and r['overlap']['core'] for r in d.values()) for k in ARMS}
    for k in ('coreGain','gainTransfer','gainLocal','advantage'):
        print(k,*[report['all'][k][p]['value'] for p in 'GC'])
    compact(OUT/'screen64.json',dict(records={p+'1'+str(t):v for (_,p,t),v in d.items()},
                                     summary=report,passed=passed))
