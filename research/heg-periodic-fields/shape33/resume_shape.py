# SPDX-License-Identifier: Apache-2.0
"""Replay G10 and finish G11 and C10. No change to draws or estimates."""
import numpy as np
from math import fsum
from pathlib import Path

import live_shape as live
from paths import read,sha,compact,eq
from bridge import shifts
from check import keep


def points(s,X,y,c,d):
    # Compare both endpoints and both trials. Use complete wavefunctions here.
    if s.crystal:
        a,h = shifts(s.parent,X.shape[0]*X.shape[1],c['shift'])
    locations = {(i,X.shape[1]-1) for i in range(8)}
    locations.update(tuple(v['index']) for v in d['influence'].values())
    out = []
    for i,j in sorted(locations):
        x = X[i,j][None]
        w,e,t,b,old,du,price,br,_,_ = y[i,j]
        u = x
        if s.crystal:
            k = i*X.shape[1]+j
            u = x+(np.array([-1,1])[:,None,None]-a[k])*h[k]/2
        z = s.ev(u,2)
        prev = s.shared.ev(u,2)
        v = z[:,4].mean()
        assert z[0,1]*z[-1,1]==np.sign(w)
        eq(z[:,1],prev[:,1])
        eq(z[:,0]-prev[:,0],du)
        eq(z[:,4],e-t)
        eq(s.K*((z[:,5:]-prev[:,5:])**2).sum(1),price)
        g = s.K*z[0,5:]@z[-1,5:]
        diff = np.array([s.kinetic(prev).mean()+v-old,s.kinetic(z).mean()-t,g-t+b])
        # Scale in units of the terms being combined, not the small residual.
        norms = [s.K*fsum(abs(a[2])+fsum(float(x)*x for x in a[5:]) for a in q)/len(q)
                 for q in (prev,z)]
        scale = np.array([*norms,abs(g)+abs(t)+abs(b)])
        tol = 16*np.finfo(float).eps*scale
        weighted = abs(w*diff)/y[:,:,0].sum()
        rec = dict(index=[i,j],sign=z[:,1],errors=diff,largeTerms=scale,roundoff=tol,
                   signedWeight=w,row=y[i,j],weighted=weighted,
                   strict=bool(abs(diff).max()<=1.e-5))
        if not rec['strict']:
            print('strict miss',rec,flush=True)
        assert (abs(diff)<=1.e-5+tol).all()
        assert max(weighted)<1.e-8
        out.append(rec)
    return out


def run():
    seen = live.ids()
    dest = live.OUT/'batch2'
    for path in sorted((live.OUT/'batch1').glob('?1?*.json')):
        keep(read(path),seen)
    for path in sorted(dest.glob('?1?*.json')):
        keep(read(path),seen)
    for path in (live.OUT/'stopped').glob('*'):
        assert sha(path)==sha(dest/path.name)
    file=live.WORK/'batch2/C11.npz'
    assert sha(file)==read(dest/'C11.json')['bank']
    live.points = points
    for p,t in [('G',0),('G',1),('C',0)]:
        live.one(2,p,t,False,seen)
    d=read(dest/'G10.json')
    assert d['cfg']['seed']==96810200
    misses=[r for r in d['point'] if not r['strict']]
    compact(dest/'reconstruction.json',dict(rows=misses,
        source=sha(Path(__file__)),control=sha(live.OUT/'stop.txt')))
    assert len(misses)>0
    eq(misses[0]['errors'],[0.,6.841670e-6,-1.525879e-5],1.e-11)


if __name__=='__main__':
    run()
