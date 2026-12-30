# SPDX-License-Identifier: Apache-2.0
"""Change the twist, holding the entire fitted state fixed. No cross-sector null."""
import argparse
import json
from pathlib import Path
import time
import resource
from itertools import product
import numpy as np
from ledger33 import OUT,read,digest,combine,difference,unique,check

STRIDE=2
BITS=(1,0)   # Model A has twist 11, B has 10. The final contrast is A - B.
KEYS=('gain','ownGain','pairedMinusOwn','balanceA','balanceB','kineticA','kineticB')
CODE=['dilation33/twist33.py','motion/bridge.py','dilation33/dilate.py','dilation33/tails.py']

def src(n,p,t,i):
    return f'local{n}{p}1{t}r{i}'

def save(file,d):
    v=json.loads(json.dumps(d,default=lambda a:a.tolist(),allow_nan=False))
    if file.exists():
        assert read(file)==v
    else:
        with file.open('x') as f:
            f.write(json.dumps(v,allow_nan=False,separators=(',',':'))+'\n')

def symmetry(n):
    # The triangular lattice has exactly 12 orthogonal automorphisms.
    # Row coordinates rotate on the right by R. If L R = U L,
    # consistency requires U @ target == source (mod 2).
    cell=np.array([[12,-8],[-2,12]]) if n==128 else 8*np.eye(2,dtype=int)
    g=np.array([[2,1],[1,2]])
    step=np.array([[0,1],[-1,1]])
    out=[]
    for reflect,k in product((0,1),range(6)):
        a=np.linalg.matrix_power(step,k)
        if reflect:
            a=a@np.array([[0,1],[1,0]])
        assert np.array_equal(a@g@a.T,g)
        u=cell@a@np.array([[cell[1,1],-cell[0,1]],[-cell[1,0],cell[0,0]]])
        if np.any(u%n):
            continue
        u=u//n
        target=(u@np.ones(2,dtype=int))%2
        out.append(dict(reflection=reflect,angle=k*60,A=a,U=u,maps=tuple(target)==(1,0)))
    return out

def orbit(n,allstates):
    G,C=allstates['G'],allstates['C']
    ops=symmetry(n)
    unit=C[0].unit
    h=[dict(twist=10+t,shellGap=g.shell[0],freeT=2*g.K*(g.site**2).sum()) for t,g in enumerate(G)]
    # Only differences of free finite-cell energies cancel the Madelung term.
    for z,g in zip(h,G):
        k=np.vstack((g.site,-g.site))
        q=k[:,None]-k[None,:]
        dist=np.linalg.norm(q,axis=-1)
        area=np.linalg.det(g.L)
        x=-(np.pi*1.e6/(n*area*g.rs))*(1/dist[dist>0]).sum()
        # Independently count occupied pairs for each reciprocal vector.
        units=2*np.pi*np.linalg.inv(g.L.T)
        uv=q@np.linalg.inv(units)
        assert abs(uv-uv.round()).max()<1.e-9
        ids=np.rint(k@np.linalg.inv(units)-np.array([1,g.tw])*.5).astype(int)
        occ=set(map(tuple,ids))
        assert len(occ)==n
        modes=np.unique(uv.reshape(-1,2).round().astype(int),axis=0)
        value=0.
        for a in modes:
            if a.any():
                value+=sum(tuple(i+a) in occ for i in ids)/np.linalg.norm(a@units)
        check(x,-value*np.pi*1.e6/(n*area*g.rs))
        z['freeX']=x
        z['freeWithoutSelf']=x+z['freeT']
    for r in ops:
        R=np.linalg.inv(unit)@r['A']@unit
        assert np.allclose(C[0].L@R,r['U']@C[0].L)
        assert np.allclose(R@R.T,np.eye(2))
        b=np.vstack((G[1].site,-G[1].site))
        a=np.vstack((G[0].site,-G[0].site))@R
        err=np.linalg.norm(a[:,None]-b[None,:],axis=-1).min(axis=1)
        r['unmatched']=np.count_nonzero(err>1.e-9)
        if n==64 and r['maps'] and r['angle']==60 and not r['reflection']:
            r['points']={}
            for p,(s,t) in allstates.items():
                from sample import load
                x=load('local',n,p,0,0)[0][:,-1]
                # Include both uniform and ordered starts. Test the full sign,
                # derivatives and a signed translation integrand as well.
                u=s.unit
                delta=np.array([.11,-.07])@u
                z=np.concatenate([x,x+delta])
                l,b=s.ev(z,2),t.ev(z@R,2)
                signs=l[:,1]*b[:,1]
                dl=b[:,0]-l[:,0]
                a=l[:,5:].reshape(-1,n,2)@R
                dgrad=b[:,5:]-a.reshape(len(z),-1)
                direct=abs(t.kinetic(b)-s.kinetic(l))
                prod=signs[:len(x)]*signs[len(x):]
                err=dict(signs=np.unique(signs),logSpan=np.ptp(dl),meanLogOffset=dl.mean(),
                         gradient=abs(dgrad).max(),kinetic=direct.max(),V=abs(l[:,4]-b[:,4]).max(),
                         pairsChanged=np.count_nonzero(prod!=1),pairs=len(prod))
                err['agrees']=bool(len(err['signs'])==1 and err['logSpan']<1.e-7 and
                                  err['gradient']<1.e-6 and err['kinetic']<1.e-5 and err['V']<1.e-6)
                r['points'][p]=err
    return dict(ops=ops,free=h)

def evaluate(states,i,x,y,d):
    from dilate import row
    from bridge import shifts
    s=states[i]
    assert d['cfg']['guide'] and s.tw==BITS[i]
    z=x[:,::STRIDE].reshape(-1,s.n,2)
    # Generate the complete sequence first, including all discarded anchors.
    a,h=shifts(s.parent,x.shape[0]*x.shape[1],d['cfg']['shift'])
    a,h=a[::STRIDE],h[::STRIDE]
    out=[]
    for j in range(0,len(z),128):
        q=slice(j,j+128)
        mid=z[q]-a[q,None,None]*h[q,None,:]/2
        out.append(np.stack([row(t,mid,h[q])[:,:7] for t in states],axis=1))
    b=np.concatenate(out).reshape(len(x),-1,2,7)
    assert np.isfinite(b).all()
    v=b[...,2]-b[...,3]
    checkV=abs(v[:,:,0]-v[:,:,1]).max()
    assert checkV<1.e-6
    ref=y[:,::STRIDE,:4]
    err=np.max(abs(b[:,:,i,1:5]-ref)/(1+abs(ref)),axis=(0,1))
    assert max(err)<2.e-6,err
    return b,dict(V=checkV,relative=err)

def estimate(n,i):
    import bridge
    from trial33 import Trial
    from sample import load,eq
    tick=time.monotonic()
    file=OUT/f'twist{n}r{i}.json'
    keys=[src(n,'C',t,i) for t in BITS]
    code={p:digest(p) for p in CODE}
    meta=dict(n=n,rep=i,stride=STRIDE,refs={k:digest(OUT/(k+'.json')) for k in keys},code=code)
    if file.exists():
        assert read(file)['meta']==meta
        return
    states=[Trial(n,'C',t,'local') for t in BITS]
    assert states[0].models==states[1].models
    rows=[]
    tests=[]
    used=set()
    for j,t in enumerate(BITS):
        x,y,d=load('local',n,'C',t,i)
        unique(used,d)
        b,err=evaluate(states,j,x,y,d)
        rows.append(b)
        tests.append(err)
    base=bridge.summarize(rows)
    ref,inf,diag=bridge.estimate(rows,True)
    swapped=bridge.estimate([a[:,:,::-1] for a in rows[::-1]])
    eq(swapped[:3],[ref[1],ref[0],-ref[2]])
    eq(swapped[-1],-ref[-1])
    # No |psi_A psi_B| amplitudes enter the estimator.
    variance=[]
    peaks=[]
    for j,f in enumerate(inf):
        g=f[...,2]-f[...,2].mean()
        pos=np.unravel_index(abs(g).argmax(),g.shape)
        variance.append(g.var())
        peaks.append(dict(sourceTwist=10+BITS[j],index=[pos[0],pos[1]*STRIDE],
                    influence=g[pos],row=rows[j][pos],squares=g[pos]**2,
                    rms=[[np.mean(v[k::2]**2)**.5 for v in np.split(g,2,axis=1)] for k in range(2)]))
    for v in peaks:
        v['share']=v['squares']/(sum(variance)*g.size) if sum(variance)>0 else 0.
        if v['share']>.1:
            base['flags'].append('gain/influence')
            from tails import derivative
            t=v['sourceTwist']-10
            s=states[BITS.index(t)]
            x,_,c=load('local',n,'C',t,i)
            a,h=bridge.shifts(s.parent,x.shape[0]*x.shape[1],c['cfg']['shift'])
            l,m=v['index']
            k=l*x.shape[1]+m
            mid=x[l,m][None]-a[k]*h[k]/2
            parts=[[derivative(model,mid+b*h[k]/2)[0] for b in (-1,1)] for model in states]
            eq([np.mean([w['exact'][-1] for w in pair]) for pair in parts],v['row'][:,3])
            v['endpoints']=parts
            err=np.array([[(a['stencils'][j]['kineticError'][-1]+b['stencils'][j]['kineticError'][-1])/2
                           for a,b in parts] for j in range(3)])
            v['fdError']=err
            if abs(err[1]).max()>.03:
                base['flags'].append('peak FD h=.001')
    paid=time.monotonic()-tick
    tau=np.array(base['diagnostics']['gainTau'])
    speed=g.size/tau/paid
    data=dict(meta=meta,errors=tests,swap=swapped,**base,variance=variance,peaks=peaks,
              essPerSecond=speed,seconds=paid,peakKiB=resource.getrusage(0).ru_maxrss)
    save(file,data)
    print(n,i,round(paid,1),base['stats']['gain']['value'],base['stats']['gain']['maxBlockSE'],
          base['flags'],[q['share'] for q in peaks],flush=True)

def controls():
    from trial33 import Trial
    import bridge
    file=OUT/'twistControls.json'
    if file.exists():
        assert read(file)['code']=={p:digest(p) for p in CODE}
        return
    start=time.monotonic()
    d=dict(bridge=bridge.selftest(),code={p:digest(p) for p in CODE},orbit={})
    for n in (64,128):
        models={p:[Trial(n,p,t,'local') for t in (0,1)] for p in 'GC'}
        d['orbit'][n]=orbit(n,models)
        print(n,d['orbit'][n]['free'],[r.get('points') for r in d['orbit'][n]['ops'] if r['maps']])
    d.update(seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    save(file,d)

def reduce_all():
    used=set()
    walk=read(OUT/'twistControls.json')
    code={p:digest(p) for p in CODE}
    assert walk['code']==code
    study=read(OUT/'study.json')
    ans={}
    for n in (64,128):
        ctrl=walk['orbit'][str(n)]
        assert json.loads(json.dumps(symmetry(n),default=lambda a:a.tolist()))==[
            {k:v for k,v in op.items() if k not in ('points','unmatched')} for op in ctrl['ops']]
        jobs=[]
        for i in (0,1):
            d=read(OUT/f'twist{n}r{i}.json')
            assert d['meta']==dict(n=n,rep=i,stride=STRIDE,code=code,refs={
                src(n,'C',t,i):digest(OUT/(src(n,'C',t,i)+'.json')) for t in BITS})
            for t in BITS:
                unique(used,read(OUT/(src(n,'C',t,i)+'.json')))
            stats=d['stats']
            a,b,c=[stats[k]['value'][0] for k in ('energyA','energyB','gain')]
            check(c,a-b)
            check(d['swap'][:3],[b,a,-c])
            # Recompute the stratified error from all 24 normalization refits.
            loo=np.array(d['diagnostics']['gainDeleted'])
            assert loo.shape==(2,12)
            check(stats['gain']['value'][1],np.sqrt(11*loo.var(1).sum()))
            jobs.append(d)
        out={k:combine([(.5,d['stats'][k]) for d in jobs]) for k in KEYS}
        vals=out['gain']
        v,se=vals['value']
        delta=np.stack([np.array(d['diagnostics']['gainDeleted'])-d['stats']['gain']['value'][0]
                        for d in jobs])/2
        vals.update(delete=[v+delta.min(),v+delta.max()],reversed=np.count_nonzero((v+delta)*v<0))
        orig=study[str(n)]['local']['panels']
        ref={p:difference(*[orig[str(10+t)][p]['E']['value'] for t in BITS]) for p in ('G','C','gap')}
        # The original G paths are independent of both C sources.
        alt=difference(ref['G'],vals['value'])
        r=max(se,vals['maxBlockSE'])
        ans[n]=dict(pooled=out,direct=ref,GminusPairedC=alt,interval3=[v-3*r,v+3*r])
        print(n,ref,vals['value'],vals['maxBlockSE'],alt,flush=True)
    save(OUT/'twist.json',ans)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=('controls','measure','reduce'))
    a=p.parse_args()
    if a.stage=='controls':
        controls()
    elif a.stage=='measure':
        for n,i in product((64,128),(0,1)):
            estimate(n,i)
    else:
        reduce_all()
