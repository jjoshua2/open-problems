# SPDX-License-Identifier: Apache-2.0
"""Frozen coefficient interpolation in the common radial basis, square 21P/30."""
import sys
import numpy as np
from base21 import bank,base,sha,compact,Parent,OUT,Path,RS,read,eq
from control import points,check
from precision21 import starts,SEED

STEPS={'Q':(.25,.25),'H':(.5,.5),'T':(.75,.75),'U':(.25,0.),'M':(0.,.25)}
PIN='c33ce403b20e71c6776f03eab727efa4cd9f1f0a'

def lift(a,b):
    """Specialization to one spin species. Indices 0 and 1 are new."""
    assert a['first']==2 and b['first']==0 and set(a)==set(b)
    v={}
    for k,p in a.items():
        z=b[k]
        if k=='first' or not p.size:
            assert not p.size and not z.size or k=='first'
            v[k]=z
        elif k in ('h0','h1','h2'):
            np.testing.assert_array_equal(p,z[2:])
            v[k]=z
        elif p.shape==z.shape:
            v[k]=p
        elif k[0] in 'ECALBe':
            w=np.zeros_like(z)
            w[tuple(slice(2,None) for _ in p.shape)]=p
            v[k]=w
        else:
            assert k[0] in 'HVW'
            n=5 if k[0]=='W' else 7
            i,j=np.triu_indices(n)
            w=np.zeros_like(z)
            w[i>=2]=p
            v[k]=w
    return v

def mix(v,b,u,m):
    ans={}
    for k,p in v.items():
        if np.array_equal(p,b[k]):
            ans[k]=p
            continue
        assert k in ('f','c','b','m','P2') or (k[0] in 'uHVWeECALB' and k[1:] in '012')
        a=u if k[0] in 'fcuHVW' else m
        ans[k]=(1-a)*p+a*b[k]
    return ans

def prepare():
    a,b=Parent('star'),Parent('regular')
    p=lift(a.p,b.p)
    x=np.concatenate([points('pilot1'),bank('stardraw2')[0][:,9],
                      starts(np.random.default_rng(SEED),48)])
    def errors(s,f):
        yy=s.evaluate(x)
        zz=f.evaluate(x)
        assert np.array_equal(yy[0][:,1],zz[0][:,1])
        d=[float(np.max(abs(i-j)/(1+abs(j)))) for i,j in zip(yy,zz)]
        assert max(d)<2.e-6,d
        return d
    f=Parent('regular')
    f.p=mix(p,b.p,0.,0.)
    lo=errors(a,f)
    f.p=mix(p,b.p,1.,1.)
    hi=errors(b,f)
    for k in b.p:
        np.testing.assert_array_equal(f.p[k],b.p[k])
    print('relative endpoint errors',lo,hi)
    meta=dict(sources=[a.ids,b.ids],size=b.model.size,n=len(x),zero=lo,one=hi,
              recipe=sha(Path(__file__)),members={})
    for key,(u,m) in STEPS.items():
        name='star'+key
        path=OUT/(name+'.npz')
        v=mix(p,b.p,u,m)
        if path.exists():
            with np.load(path,allow_pickle=False) as z:
                assert set(z.files)==set(v)
                for k in v:
                    np.testing.assert_array_equal(z[k],v[k])
        else:
            np.savez(path,**v)
        s=Parent(name)
        sign=int((s.log(x)[:,1]!=a.log(x)[:,1]).sum())
        if not m:
            assert sign==0
        pilot=points('pilot1')
        try:
            check(s,pilot,s.evaluate,name)
            passed=True
        except AssertionError:
            # Preserve the original stencil failure, demand independent AD.
            receipt=read(OUT/(name+'check.json'))
            assert receipt['ids']==s.ids
            z,e,t=s.evaluate(pilot)
            eq(e,receipt['energy'])
            eq(t,receipt['kinetic'])
            assert np.max(abs(np.asarray(receipt['stencils'][-1]['Terror'])))>=.05
            np.savez(OUT/(name+'ref.npz'),x=RS*pilot.reshape(len(pilot),-1),
                     logpsi=z[:,0]+1j*np.pi*(z[:,1]<0),grad=z[:,5:]/RS,T=t)
            passed=False
        meta['members'][key]=dict(scalar=u,motion=m,signChanges=sign,ids=s.ids,stencil=passed)
        print(name,u,m,sign)
    compact(OUT/'ablateBuild.json',meta)

def draw(key,r):
    from direct_tails import INDEX,investigate
    pin=(INDEX/'verifier/REVISION').read_text().strip()
    assert pin==PIN,pin
    name='star'+key
    s=Parent(name)
    assert s.ids==read(OUT/'ablateBuild.json')['members'][key]['ids']
    d=read(OUT/(name+'jax.json'))
    assert d['points']==19 and d['dlog']<1.e-7 and d['dgrad']<1.e-6 and d['dT']<.0001,d
    j=list(STEPS).index(key)
    file=name+'draw'+str(r)
    n=1024 if r<2 else 2048
    base(s,file,21990100+10*j+r,r%2,n,n,64)
    if not r%2:
        compact(OUT/(file+'tail.json'),dict(pin=pin,stat=investigate(file)))
    from angle21 import compare
    compare('star',name,'stardraw'+str(r),file,'ablate'+key+str(r))

if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='build':
        prepare()
    else:
        for key in sys.argv[2:]:
            draw(key,int(sys.argv[1]))
