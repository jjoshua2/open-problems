# SPDX-License-Identifier: Apache-2.0
"""Check high-influence transfers at the archived coordinates, retaining all rows."""
from itertools import product
from pathlib import Path
import time
import resource
import numpy as np
from sample import load,read,eq,sha,compact
from trial33 import Trial,OUT
from share33 import NAMES,SOURCES,parameters,test,evaluate
from tails import verify

def run():
    tick=time.monotonic()
    out={}
    for source,n,p,t in product(SOURCES,(64,128),'GC',(0,1)):
        key=f'share{source}{n}{p}1{t}'
        d=read(OUT/(key+'.json'))
        assert d['meta']['script']==sha(Path('dilation33/share33.py'))
        j=d['influence']
        peaks=sorted({tuple(v['index']) for v in j.values() if v['squareShare']>.1})
        if not peaks:
            continue
        x,y,c=load(source,n,p,t,SOURCES[source])
        s=Trial(n,p,t,source)
        target=Trial(n,p,t,'local')
        params,_,_=parameters(target)
        ref=int(source=='local')
        rows=[]
        for a,b in peaks:
            one=x[a,b][None]
            r=verify(s,c['cfg'],x,y,a,b)
            r['gradientErrors']=test(target,one,params)
            v=evaluate(target,one,params)[0]
            change=v-v[ref]
            w,e=y[a,b,:2]
            f={}
            for name,z in zip(NAMES,change):
                v=e+s.K*np.dot(z[2:],z[2:])
                f[name]=(v-d['stats'][name]['value'][0])*w*np.exp(2*z[0])/d['weights'][name]['mean']
            r['influence']={}
            for k,val in j.items():
                if (a,b)==tuple(val['index']):
                    eq(y[a,b],val['row'])
                    h=sum(coeff*f[name] for name,coeff in d['forms'][k].items())
                    eq(abs(h),val['maximum'],1.e-5)
                    r['influence'][k]=h
            rows.append(r)
            print(key,a,b,*[r[k] for k in ('gradPass','kineticPass','balancePass')],
                  np.max(abs(r['difference'][1])),max(r['gradientErrors'][-1]))
        out[key]=dict(rows=rows,source=sha(OUT/(key+'.json')))
    compact(OUT/'sharepoints.json',dict(results=out,seconds=time.monotonic()-tick,
            script=sha(Path(__file__)),peakKiB=resource.getrusage(0).ru_maxrss))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    run()
