"""Independent square and cubic evaluation in Cartesian bohr.

Run from research/heg-periodic-fields, with this directory on the Python path.
The default cubic state is the measured residual at 14/90.
"""
import sys,json
from pathlib import Path
from itertools import product
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
sys.path.insert(0,str(here.parent/'return'))
import evaluator,evaluator3,state

def params_for(instance,variant=None):
    q=instance['params'];n=int(q['N_up'])+int(q['N_dn']);r=float(q['rs'])
    if r!=int(r):raise ValueError('Integer radii required')
    if instance['model']=='HEG2D':
        d=json.loads((here/'data'/f'size_{n}_{int(r)}.json').read_text())
        return dict(base=np.array(d['base']),coeff=np.array(d['coeff'][variant or 'predict']))
    if (n,r)!=(14,90):raise ValueError('Cubic residual fitted for 14/90 only')
    p=evaluator3.params_for(instance)
    key=variant or 'linearize'
    f='tied' if key=='tie' else 'residual_14_90'
    p['residual']=np.array(json.loads((here/'data'/(f+'.json')).read_text())[key])
    return p

def make(instance,xp=np):
    q=instance['params']
    n=int(q['N_up'])+int(q['N_dn']);r=float(q['rs'])
    if instance['model']=='HEG2D':
        if (n,r) not in [(49,10),(81,10),(98,10),(98,20)] or instance['lattice']!='square' or q.get('twist','Gamma')!='Gamma':
            raise ValueError('Unsupported geometry')
        if int(q['N_up'])!= (n if n%2 else n//2):raise ValueError('Spin sector mismatch')
        return evaluator.make(n,r,xp)
    if (n,r)!=(14,90):raise ValueError('Cubic residual fitted for 14/90 only')
    base=state.make(instance,xp)
    k=2*np.pi/(14*4*np.pi/3)**(1/3)
    spin=np.arange(n)<7
    same=xp.asarray(spin[:,None]==spin[None,:])
    mask=xp.asarray(~np.eye(n,dtype=bool))
    modes=np.array([v for v in product(range(-3,4),repeat=3) if v>(0,0,0)])
    shell=(modes*modes).sum(1)
    G=[xp.asarray(k*modes[shell==m].T) for m in (1,2,3,4,5,6,8,9,10,11,12,13)]
    def cap(z):return z/(1+(z/1.5)**6)**(1/6)
    def single(p,x):
        sign,b=base(p,x)
        # Isolate the fixed spectrum when the residual correction requests it.
        pure=base(dict(base=p['base'],correction=p['correction']),x)[1]
        pos=x.reshape(n,3)/r
        a=(pos[:,None]-pos)*k
        v=1-xp.cos(a)
        t=(v+v*v/6+2*v**3/45).sum(2)/k**2
        s=xp.sin(a)*(1+v/3+2*v*v/15)/k
        T=(s[:,:,:,None]*s[:,:,None,:]-xp.eye(3)*(s*s).sum(2)[:,:,None,None]/3).reshape(n,n,9)
        terms=[];first=[]
        for w in (.48,.68,.95,1.35):
            g=xp.exp(-t/w**2)*mask
            parts=[(g*m).sum()/2 for m in (same,~same)]
            for h in (s,T):
                u,j=[h*(g*m)[:,:,None] for m in (same,~same)]
                parts.extend([(u.sum(1)**2).sum()-(u*u).sum(),(j.sum(1)**2).sum()-(j*j).sum(),
                              2*(u.sum(1)*j.sum(1)).sum()])
            terms.extend(parts);first.extend(parts[:5])
        for q in G:
            phase=pos@q
            terms.append((xp.cos(phase).sum(0)**2+xp.sin(phase).sum(0)**2-n).sum())
        c=p['sixth']
        value=cap(xp.stack(first)@c[:-1]+c[-1])
        terms.extend([value,b-pure])
        z=p['residual']
        return sign,b+value+cap(xp.stack(terms)@z[:-1]+z[-1])
    return single

def build(instance):
    import jax
    import jax.numpy as jnp
    return jax.vmap(make(instance,jnp),in_axes=(None,0))
