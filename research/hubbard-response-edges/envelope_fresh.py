"""Preregistered fresh bridge contrast. Run once both measurements finish, or with a side length."""
import sys
import numpy as np
from envelope import Point,estimator,coefficients
from envelope_diagnose import restore
from bridge_stats import weights,STRIPES
from joint import contrast,kernel,local,cost,REF
from analyze import paired,save
from step_curve import basis
from motif import child

def read(n):
    seed={16:84061,32:84067}[n]
    parts=[]
    for i in range(4):
        with np.load(f'newenv{n}_part{i}.npz') as f:
            assert int(f['seed'])==seed and int(f['stride'])==4 and float(f['err'])<1.e-7
            if i==0:
                assert f['accept'].shape==(272,40) and f['phase'].shape==(272,40)
                assert f['diag'][:,-1].max()<1.e-6 and float(f['initial_err'])<1.e-6
                acc=f['accept'][-80:]
                print(n,'seed',seed,'kept acceptance',acc.mean(),'max discrepancy',f['diag'][:,-1].max())
            parts.append([f[k] for k in ('X','x','y','rows','m')])
    X,x,y,r,m=[np.concatenate(v) for v in zip(*parts)]
    expected=np.random.default_rng(seed+20000).integers(4,size=(20,40))
    assert np.array_equal(r,4*np.arange(20)[:,None]+expected)
    assert X.shape==(80,40,6*n) and x.shape==(80,40,8,4) and y.shape==(20,40,8,4)
    for o in [x,y]:assert np.isfinite(o).all() and np.all(abs(o[...,1])==1)
    assert np.array_equal(X[1:][~acc[1:]],X[:-1][~acc[1:]])
    Y=child(X,r,m)
    for Z in [X,Y]:
        for b in (1,2):assert (np.count_nonzero(Z&b,axis=-1)==42*(n//16)).all()
    l=np.arange(6*n)
    nbr=np.stack([((l//n+s)%6)*n+l%n for s in [-1,1]]+
                 [(l//n)*n+(l+s)%n for s in [-1,1]],1)
    for w,meta in zip(X[r,np.arange(40)].reshape(-1,6*n),m.reshape(-1,5)):
        deg,s,i,j,b=meta
        assert b in (1,2) and j in nbr[i] and w[i]&b and not w[j]&b
        assert s==(-1)**np.count_nonzero(w[min(i,j)+1:max(i,j)]&b)
        assert deg==sum(np.count_nonzero(((w[:,None]&bit)>0)&((w[nbr]&bit)==0)) for bit in [1,2])
    print(n,'checked fillings, rejections, edge schedule, all 800 degrees and signs')
    return x,y,r,m

def study(n,inputs,quiet=False):
    a,b,j,m=inputs
    w=np.ones(8) if n==16 else np.sqrt([1.,2.,1.])
    x,y=Point(a,w),Point(b,w)
    c=coefficients()
    def pair(rule):return x.response(rule,n,c),y.response(rule,n,c)
    k=kernel(a,b,j,m,n,STRIPES['eight' if n==16 else 'three'])
    pr=kernel(a,b,j,m,n,STRIPES['eight' if n==16 else 'one'])
    pr_raw=local(pr,n,0.)*weights(a)
    original=cost(k,1+basis(k[1],n)@c,1+basis(k[2],n)@c)*weights(a)
    raw=estimator(x,y,j,m,6*n,*pair('raw'),.5)
    np.testing.assert_allclose(raw,local(k,n,0.)*weights(a),atol=1e-11,rtol=1e-11)
    D,F=pair('half')
    old=pair('mixed')
    for lam in (.5,.1,1.):
        vals={'raw':raw,'mixed':estimator(x,y,j,m,6*n,*old,lam),
              'half':estimator(x,y,j,m,6*n,D,F,lam),
              'restored':estimator(x,y,j,m,6*n,restore(x,D),restore(y,F),lam)}
        flips=(x.A+D)*x.A<0
        for rule,t in vals.items():
            with np.errstate(invalid='ignore'):
                row=paired(np.concatenate([raw[...,:2],t],-1))
                if rule=='raw':row['max_abs_edge_share']=0.
                row['pr_se']=paired(np.concatenate([pr_raw[...,:2],vals['mixed']],-1))['host_se']
            for name,z in [('pr',pr_raw),('mixed',vals['mixed']),('restored',vals['restored']),('old_balance',original)]:
                d,se,worst=contrast((1,t),(-1,z))
                row['vs_'+name]=d;row['vs_'+name+'_se']=se;row['worst_'+name]=worst
            for label,sl in [('first',slice(0,40)),('second',slice(40,80))]:
                row[label+'_vs_mixed']=contrast((1,t[sl]),(-1,vals['mixed'][sl]))[0]
            row['pr_mean']=pr_raw[...,0].sum()/pr_raw[...,1].sum()
            row['half_flip_rows']=int(flips.any(-1).sum())
            row['half_flip_mass']=((x.A+D)[flips]**2).sum()/((x.A+D)**2).sum()
            row['max_weight_share']=t[...,1].max()/t[...,1].sum()
            if not quiet and (lam==.5 or rule=='half'):
                print(n,lam,rule,'E, SE',round(row['candidate'],8),round(row['candidate_se'],8),
                      'gain vs raw, mixed, PR parent and restored (millionths)',
                      np.round([1e6*row[k]*(1 if k.endswith('_se') else -1) for k in
                      ['delta','delta_se','vs_mixed','vs_mixed_se','vs_pr','vs_pr_se','vs_restored','vs_restored_se']],2))
            yield dict(ly=n,rule=rule,aux=lam,**row)

def run(n):
    rows=list(study(n,read(n)))
    ans=[r for r in rows if r['rule']=='half']
    assert len(ans)==3 and ans[0]['aux']==.5
    passed=ans[0]['vs_mixed']<-3*ans[0]['vs_mixed_se'] and all(r['vs_mixed']<0 for r in ans)
    print(n,'primary gate',passed,flush=True)
    save(f'newenv{n}_test.csv',rows)
    return passed

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    flags=[run(n) for n in (map(int,sys.argv[1:]) if sys.argv[1:] else [16,32])]
    if len(flags)==2:print('both cells pass',all(flags))
