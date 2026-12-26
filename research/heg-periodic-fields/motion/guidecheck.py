"""Fresh gradient-tilted samples. Weighted diagnostics and independent E."""
from pathlib import Path
import json, os, sys
import numpy as np
from gas import Gas
from umbrella import run
from uncertainty import _motion
from direct import digest, CROSS
from readout import combine,write,summarize,ratio_rows,geometry

MODEL='guide31GCross'
N=128
R=31


def check(rep,t):
    assert digest(MODEL)==CROSS['G']
    name=f'umbrella{MODEL}t1{t}s{rep}'
    path=Path('work/grid',name+'.npz')
    os.environ['HEG_REPLAY']='1'
    if not path.exists():
        run(N,R,t,rep=rep,count=8192,fit=MODEL)
    d=json.loads(Path('grid/data',name+'.json').read_text())
    assert (d['fit'],d['n'],d['rs'],d['tw'],d['rep'])==(MODEL,N,R,t,rep)
    assert d['seed']==1652200+10000*rep+100*t and d['rev']<1e-6 and d['c']==3*N
    with np.load(path,allow_pickle=False) as f:
        x,y=f['x'],f['rows']
    assert x.shape==(12,8192,N,2) and y.shape==(12,8192,7) and x.dtype==y.dtype==np.float64
    assert d['motion']==_motion(x,name) and d['motion']['minFrequency']>.3
    s=Gas(N,t,'gasP',MODEL,R)
    idx=np.array([0,1024,4096,8191])
    z=s.ev(x[:,idx].reshape(-1,N,2),2)
    q=(z[:,5:]**2).sum(1)
    g=s.kinetic(z)
    ref=y[:,idx].reshape(-1,7)
    error=abs(np.c_[g+z[:,4],g,g-s.K*q,q/d['c']]-ref[:,1:5]).max(0)
    assert max(error)<1.e-5
    w,e,h,b,a=y[:,:,:5].transpose(2,0,1)
    np.testing.assert_allclose(w,1/(1+a),atol=1e-14,rtol=0.)
    np.testing.assert_allclose(w*b,w*(h+s.K*d['c'])-s.K*d['c'],atol=1e-8)
    star=geometry(N)[1]['Bragg']
    power=np.array([(abs(np.exp(1j*(v@star.T)).mean(1))**2).mean(1) for v in x])
    items={k:ratio_rows(v,w) for k,v in dict(E=e,T=h,V=e-h,B=b,Bragg=power,
               tailB=b*(a>10),tailProb=a>10,coreB=b*(a<=10)).items()}
    result=summarize(items)
    for k,j in [('E','E'),('B','balance'),('T','kinetic'),('tailB','tailBalance')]:
        np.testing.assert_allclose(result['stats'][k]['value'],d['stats'][j]['value'],atol=1e-6,rtol=0.)
    for a in result['stats'].values():
        a['ESSperSecond']=w.size/(d['seconds']*a['tau'])
    result.update(key=name,seed=d['seed'],sha=digest(MODEL),error=error,seconds=d['seconds'],
                  peakKiB=d['peakKiB'],motion=d['motion'],tailCounts=d['tailCounts'])
    write('stats_'+name,result)
    return result


if __name__=='__main__':
    reps=list(map(int,sys.argv[1:]))
    assert reps and min(reps)>=11 and len(set(reps))==len(reps)
    z=[check(i,t) for i in reps for t in range(2)]
    assert len({u for a in z for u in a['motion']['chainIDs']})==12*len(z)
    def group(rows):
        return {k:combine([(1/len(rows),v['stats'][k]) for v in rows]) for k in rows[0]['stats']}
    out=dict(all=group(z),twists={str(10+t):group(z[t::2]) for t in range(2)},
             jobs=[v['key'] for v in z],seconds=sum(v['seconds'] for v in z),
             peakKiB=max(v['peakKiB'] for v in z))
    write('guide'+'_'.join(map(str,reps)),out)
    print('guided Cross',*(np.round(out['all'][k]['value'],5) for k in ['E','B','tailB']))
