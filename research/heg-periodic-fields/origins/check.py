"""Archive and transfer checks. Requires only NumPy and the research files."""
from pathlib import Path
import numpy as np,json,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from origins import transfer,state54
root=Path(__file__).resolve().parent/'data'
def read(k):return json.loads((root/(k+'.json')).read_text())
def check():
    def finite(v):
        if isinstance(v,list):return all(finite(t) for t in v)
        if isinstance(v,dict):return all(finite(t) for t in v.values())
        return not isinstance(v,float) or np.isfinite(v)
    for p in root.glob('*.json'):assert finite(read(p.stem)),p
    for item in ['58_75','90_37','114_50','98_110']:
        s=read('predict'+item)
        assert abs(s['t']-transfer.predict(s['r']))<1e-8
        assert abs(s['local']['root'][0])<.7
        assert s['local']['atRoot']['ess']>.95
    a=read('swap');assert 2.6<a['shift']['spin'][0]<3.8
    assert all(abs(a['shift'][k][0])<.5 for k in ['bf','charge'])
    for n in [26,74]:
        for r in [60,90]:assert read('far%d_%d'%(n,r))['gainLinear'][0]>0
    assert len(read('order'))==12 and len(read('local'))==15
    assert read('color')['ideal']['error']<1e-10
    assert read('color')['tight']['phonon']['mean'][3]>0
    c=read('phonons')
    assert all(t.get('cartError',0)<1e-10 and t.get('alphaError',0)<1e-10 for t in c)
    assert abs(c[1]['eta']+.3101584884324)<1e-8
    assert all(a['filters']['fixed']>.99 and a['error']<1e-9 for a in read('gaussian'))
    for r in [90,120]:
        t=read('trial')[str(r)]
        assert t['cubicError']<1e-5 and t['1.0']['gain'][0]>0
        ref=read('gaussian')[0]['data'][str(r)]['gaussian']
        assert abs(t['gaussian'][0]-ref)<4*t['gaussian'][1]
    for r in [30,90]:
        for stage in ['initial','amplitude','node','post','second']:
            assert state54.weights(r,stage).shape==(69,)
        assert read('fluid54_'+str(r))['check']['agreement']<1e-6
    assert max(a['log'] for a in read('verify54').values())<1e-8
    assert len(read('restart'))==2 and read('summary')['restartDirect'][0]>0
    assert read('peaks')['18']['neel'][0]>read('peaks')['18']['second']['all'][0][0]
    assert read('midpoint')['transferred']['test']['score']['ess']>.9
    c=read('color')['tight']['phonon']
    assert np.isclose(c['random'][1],3*c['charge2']/(53*51))
    assert c['pair2']<0 and c['pair2Null']>0
    assert read('spectator')['mixAAA']['wide']['pair']['ess']>.9
    z=read('repeatstar')
    assert z['ess']>.95 and abs(z['total'][0]-z['radial'][0]-z['extra'][0])<1e-9
    assert abs(z['step']-read('residual')['star74']['orthogonal']['step'])<1e-12
    v=read('checkstar')
    assert max(v['log'],v['grad'])<1e-7 and not any(t['added'] for t in v['compression'].values())
    print('Passed',len(list(root.glob('*.json'))),'archive files and portable function checks.')
if __name__=='__main__':check()
