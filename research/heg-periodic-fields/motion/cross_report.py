"""Cross gate and independent guided comparisons. No pooling across designs."""
import sys
import numpy as np
from readout import read, write, combine

PRIMARY='gap128r31X0X1X2X3X4X5'


def project(v):
    return {k:v[k] for k in ['value','start','time','lagSE','maxBlockSE']}


def gap(g,c):
    return combine([(1,g),(-1,c)])


def report(gas,crystal):
    x=read(PRIMARY)
    g=read(gas)
    c=read(crystal)
    z=x['all']
    out=dict(primary=PRIMARY,fluid=gas,crystal=crystal,flags=x['flags'],extreme=x['weights'])
    for k in ['E','bounded']:
        h=z[k]['gap']
        sign=np.sign(h['value'][0])
        same=all(np.sign(a[k]['gap']['value'][0])==sign for a in [*x['halves'],*x['twists'].values()])
        out[k]=dict(bothTwistsAndBothHalves=bool(same),SEratio=abs(h['value'][0])/h['value'][1],
                    blockRatio=abs(h['value'][0])/h['maxBlockSE'])
    for j in ['all','10','11']:
        def table(a):
            return a['all'] if j=='all' else a['twists'][j]
        r,s,t=map(table,(x,g,c))
        results={}
        for name in ['E','T','B','Bragg']:
            guided=gap(s[name],t[name])
            results[name]=dict(direct=project(r[name]['gap']),guide=project(guided),
                change=project(gap(guided,r[name]['gap'])),
                Gshift=project(gap(s[name],r[name]['G'])),
                Cshift=project(gap(t[name],r[name]['C'])))
        out[j]=results
    # Separate guided data in both arms. Never count a repeated reference twice.
    streams=[]
    ids=[]
    for k in x['jobs']+g['jobs']:
        a=read('stats_'+k)
        streams+=a['streams'] if 'streams' in a else [a['seed']]
        ids+=a['motion']['chainIDs']
    for k in c['jobs']:
        a=read(k)
        streams.extend([a['cfg']['seed']+j for j in range(3)])
        ids+=a['motion']['chainIDs']
    assert len(set(ids))==len(ids) and len(set(streams))==len(streams)
    out.update(independentChains=len(ids),streams=streams)
    target='summary_'+gas+'_'+crystal
    write(target,out)
    print(target,out['all']['E']['guide']['value'],out['all']['E']['Gshift']['value'])


if __name__=='__main__':
    report(*sys.argv[1:])
