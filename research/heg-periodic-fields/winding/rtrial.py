"""R displacement at rs=30 with its matched amplitude. NumPy and JAX."""
import trials,portable as pt,numpy as np,json
from pathlib import Path
factor=trials.factor
Cache=trials.Cache  # outer correction only
def record(tag):
    return json.loads((Path(__file__).parent/'data'/'rweights.json').read_text())[tag]
def make_square(n,xp=np):
    """Returns sign and log amplitude. X in bohr. Spin-up particles first."""
    if n not in [74,114]:raise ValueError('expected 74 or 114')
    z=record('mixS74' if n==74 else 'slopeS114')
    outer=factor(z,xp);L=np.sqrt(np.pi*n)
    def backflow(x):
        return z['node'][1]*pt.fields(xp,x[:,None]-x[None,:],2*np.pi/L)[1].sum(1)
    f=pt.evaluator.make_square('g'+str(n)+'_30',xp,backflow=backflow)
    def logpsi(X):
        s,a=f(X);return s,a+outer(X.reshape(n,2)/30.)
    return logpsi
