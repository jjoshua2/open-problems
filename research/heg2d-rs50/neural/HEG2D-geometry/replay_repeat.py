# SPDX-License-Identifier: Apache-2.0
"""Retrospective replication of longer backflow and direct bridge to the spin-response state."""
from replay_geometry import *
extra=[642831,642832,642891,642892]
def analyze(s):
    older=s in extra
    tag='repeat' if older else 'depth'
    d=dict(np.load(out/f'{tag}{s}.npz'))
    if s in fresh:
        other=out
    else:
        package,sub=('HEG2D-wave-backflow','flow') if older else ('HEG2D-joint-wave','combined')
        other=root.parent/package/sub
        if not other.exists():other=root/sub
    d['spin8']=np.load(other/f'bridge{s}.npz')['joint']
    contrasts={}
    for key in ['scaled18-joint','scaled24-joint','scaled24-scaled18','fixed18-joint','increment18-joint','increment18-scaled18','tied18-joint','scaled18-fixed18','scaled24-fixed24','triples-joint','scaled18-spin8','joint-spin8']:
        a,b=key.split('-')
        contrasts[key]=contrast(d[a],d[b])
    for key in ['joint','scaled18','scaled24']:
        e=d[key].copy()
        e[:,:,1]=0.
        contrasts[key]=contrast(d[key],e)
    return dict(contrasts=contrasts,overlap=stats(d['scaled18'])[3],logweight_rhat=split(d['scaled18'][:,:,0]))
def run():
    allseeds=fresh+archive+extra
    rows={s:analyze(s) for s in allseeds}
    results={}
    for key in rows[fresh[0]]['contrasts']:
        def mean(ss):return combine([rows[s]['contrasts'][key]['value'] for s in ss])
        def pool(ss):return combine([mean(ss[::2]),mean(ss[1::2])])
        block=dict(fresh=mean(fresh),archived=mean(archive),extra=pool(extra),all=pool(allseeds),
                   base310052=mean(allseeds[::2]),base685120=mean(allseeds[1::2]))
        results[key]=block
        print(key,np.round(list(block.values()),4).ravel())
    doc=json.dumps(dict(rows=rows,estimates=results),indent=2,allow_nan=False)
    dest=out/'repeat.json'
    if dest.exists():
        def check(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:check(a[k],b[k])
            else:np.testing.assert_allclose(a,b,atol=1e-8,rtol=1e-9)
        check(json.loads(doc),json.loads(dest.read_text()))
        print('Depth and spin-reference comparison verified.')
    else:dest.write_text(doc)
if __name__=='__main__':run()
