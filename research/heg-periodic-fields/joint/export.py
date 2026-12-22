"""Reuse the previous square reference exactly, wrapping a second smooth residual."""
from pathlib import Path
import json
d=Path('joint');z=json.loads((d/'data/residuals.json').read_text());p=json.loads(Path('response/square.json').read_text())
out={'square':{k:v for k,v in p['square'].items() if k.startswith('alt')},'residuals':{k:z[k] for k in ['S74','B90']}}
(d/'weights.json').write_text(json.dumps(out,indent=1)+'\n')
s=Path('response/evaluator.py').read_text().replace('square.json','weights.json').replace('def log_patch(xp,x,p,triangular=False):','def log_patch(xp,x,p,triangular=False,raw_output=False):')
s=s.replace('    return gate(raw+p[30]+(quad[np.tril_indices(4)]*p[20:30]).sum(),2.,2)','''    value=raw+p[30]+(quad[np.tril_indices(4)]*p[20:30]).sum()
    return value if raw_output else gate(value,2.,2)''')
s=s.replace('def make_square(','''def gaussian(xp,x):
    n,d=x.shape
    L=(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    k=2*np.pi/L
    angle=k*(x[:,None]-x[None,:])
    v=1-xp.cos(angle)
    t=(v+v**2/6+2*v**3/45).sum(-1)/(k*k)
    f=xp.sin(angle)*(1+v/3+2*v*v/15)/k
    h=xp.exp(-2*t)[:,:,None]*f
    return (h.sum(1)**2).sum()-(h*h).sum()

def log_residual(xp,x,record):
    """Balanced spin blocks. Coordinates scaled by rs, cubic or square cells only."""
    n,d=x.shape
    c=record["coeff"]
    p=xp.asarray(c[:30]+[n*record["offsetPerParticle"]])
    return xp.arcsinh(log_patch(xp,x,p,raw_output=True)+c[30]*gaussian(xp,x))

def make_square(''').replace("key='alt114_30'","key='g114_30'").replace("    z=_read()['square'][key];","""    if key not in ('alt74_30','alt114_30','g74_30','g114_30'):
        raise ValueError('Choose g74_30 or g114_30 for the correction, alt74_30 or alt114_30 for the parent.')
    model=_read();rec=model['residuals']['S74']
    z=model['square'][key.replace('g','alt')];""").replace('        return sign,J+',"""        if key.startswith('g'):J+=log_residual(xp,x,rec)
        return sign,J+""")
(d/'evaluator.py').write_text(s)
