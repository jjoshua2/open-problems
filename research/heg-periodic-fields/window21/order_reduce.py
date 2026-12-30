# SPDX-License-Identifier: Apache-2.0
"""Pooled, signed changes of the four shell powers and disjoint angular probes."""
import math
from reduce21 import DATA,read,check_unique,combine,same
import json

def pool(a,b):
    def together(k):
        return combine([m[k] for m in (a,b)])
    def rms(x,y):
        return math.hypot(x,y)/2
    v,w=a['value'],b['value']
    return dict(value=together('value'),between=[v[0]-w[0],math.hypot(v[1],w[1])],
        time=together('time'),start=together('start'),lag=rms(a['lagSE'],b['lagSE']),
        block=max(rms(a['blocks'][k],b['blocks'][k]) for k in a['blocks']))

def main():
    c=read('orderCheck')
    a,b=read('order2'),read('order3')
    check_unique(a['parent']+b['parent'])
    for i,x in enumerate((a,b),2):
        ref=read(f'longControl{i}angle')
        assert ref['banks']==x['banks']
        same(ref['ratio'],x['ratio'])
    out={}
    for key,free in zip(c['names'],c['free']):
        v={h:pool(a['stats'][h+'_'+key],b['stats'][h+'_'+key]) for h in ['a','b','change']}
        out[key]=dict(free=free,**v)
        p=v['change']
        same(p['value'][0],v['b']['value'][0]-v['a']['value'][0])
        print(key,*('%.7g'%q for q in [free,*v['a']['value'],*v['b']['value'],*p['value'],p['block'],p['lag']]))
    raw=json.dumps(out,indent=1,allow_nan=False)+'\n'
    path=DATA/'orderSummary.json'
    if path.exists():
        assert raw==path.read_text()
    else:
        path.write_text(raw)

if __name__=='__main__':
    assert __debug__
    main()
