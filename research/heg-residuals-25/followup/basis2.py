"""D4-adapted pair correlations and selected distinct-particle triples. Atomic units."""
from itertools import product
from pathlib import Path
import json
import numpy as np
from scan import TRI, L, label

N = 21
SCALE = 1e6 / N
T20 = 'T20_20_25_25'
T19 = 'T19_17_25_26'
TRIPLES = [T20,T19,'T23_25_26_29','T24_26_26_32','T24_20_32_36','T20_17_25_32']
Q = np.array([(i,j) for i,j in product(range(-13,14),repeat=2)
              if (i,j)>(0,0) and i*i+j*j<169])
K = Q*(2*np.pi/L)
L2 = (K*K).sum(1)
RAD = np.linalg.norm(Q,axis=1)
LOOKUP = {tuple(q):i for i,q in enumerate(Q)}
# Individual low orbits. At short distances use a radial hat basis,
# with half-integer knot spacing and zero at radius 13.
P = {}
for h in Q[RAD<=6]:
    P['P'+label(h)] = np.array([float(label(h)==label(q)) for q in Q])
for j in range(12,26):
    P['K'+str(j)] = (RAD>6)*np.maximum(0., 1-abs(2*RAD-j))
A = np.column_stack([v/v.sum() for v in P.values()])
NAMES = list(P)+TRIPLES
COORDS = []
for key in TRIPLES:
    t = TRI[key]
    idx = np.array([[LOOKUP[tuple(q)] if tuple(q)>(0,0) else
                     len(Q)+LOOKUP[tuple(-q)] for q in h] for h in t])
    COORDS.append((idx,t*(2*np.pi/L)))


def features(x):
    """Return F, grad F, Laplacian F for a batch of points."""
    batch = len(x)
    pos = x.reshape(batch,N,2)
    # Reuse 2 complex exponentials per electron.
    phase = pos*(2*np.pi/L)
    a = np.cos(phase)+1j*np.sin(phase)
    z = np.empty((*a.shape,13),complex)
    z[:,:,:,0] = 1
    for j in range(1,13):
        z[:,:,:,j] = z[:,:,:,j-1]*a
    px = np.take(z[:,:,0],Q[:,0],axis=2)
    py = np.take(z[:,:,1],abs(Q[:,1]),axis=2)
    py.imag *= np.where(Q[:,1]<0,-1,1)
    phi = px*py
    rho = phi.sum(1)
    power = (rho.real**2+rho.imag**2)/N
    dp = (phi.real*rho[:,None,:].imag-phi.imag*rho[:,None,:].real)*(2/N)
    f = np.empty((batch,len(NAMES)))
    grad = np.empty((batch,N,2,len(NAMES)))
    lap = np.empty_like(f)
    m = len(P)
    f[:,:m] = power@A
    lap[:,:m] = (-2*(power-1)*L2)@A
    for dim in range(2):
        grad[:,:,dim,:m] = dp@(K[:,dim,None]*A)
    both = np.hstack((rho,rho.conj()))
    for j,(ix,k) in enumerate(COORDS,m):
        # Use one representative of each conjugate pair.
        q = both[:,ix]
        k2 = (k*k).sum(2)
        p = abs(q)**2
        t = q.prod(2).real
        u = N**1.5*len(k)
        f[:,j] = (t-p.sum(2)+2*N).sum(1)/u
        l = -k2.sum(1)*t + 2*(k2*(p-N)).sum(2)
        g = np.zeros_like(pos)
        for a in range(3):
            b,c = (a+1)%3,(a+2)%3
            s = q[:,:,b]*q[:,:,c]-2*q[:,:,a].conj()
            v = np.take(phi,ix[:,a]%len(Q),axis=2)
            v.imag *= np.where(ix[:,a]>=len(Q),-1,1)
            g -= (v*s[:,None,:]).imag @ k[:,a]
            l -= 2*(k[:,b]*k[:,c]).sum(1)*p[:,:,a]
        grad[:,:,:,j] = g/u
        lap[:,j] = l.sum(1)/u
    return f,grad.reshape(batch,42,-1),lap


def blocks(x):
    for i in range(0,len(x),128):
        ix = slice(i,i+128)
        yield ix,features(x[ix])


def nested():
    # Each matrix takes single-orbit features into the restricted basis.
    eye = np.eye(len(NAMES))
    def col(k):
        return eye[:,NAMES.index(k)]
    radial = [col(k) for k in P if k not in ('P05','P34')]
    radial.append((col('P05')+2*col('P34'))/3)
    square = [col(k) for k in P]
    return dict(radial=np.stack(radial+[col(T20)],1),
                square=np.stack(square+[col(T20)],1),
                primary=np.stack(square+[col(T20),col(T19)],1),
                broad=eye)


def train():
    """Second-order energy expansion around the original parent, fit on old data only."""
    seeds = [390253,390254]
    mats, vals, ens = [],[],[]
    for seed in seeds:
        z = np.load(f'39/{seed}.npz')
        x = z['x'].reshape(-1,42)
        e = z['e'].ravel()
        ens.append(e-e.mean())
        gram = np.zeros((len(NAMES),len(NAMES)))
        for ix,(f,g,l) in blocks(x):
            vals.append(f)
            grad = g.reshape(-1,len(NAMES))
            gram += grad.T@grad
        mats.append(gram)
        print('processed',seed,flush=True)
    e = np.concatenate(ens)
    f = np.vstack(vals)
    mu = f.mean(0)
    df = f-mu
    b = 2*(df.T@e)/len(e)
    metric = sum(mats)/len(e)
    h = metric + (4/len(e))*df.T@(e[:,None]*df)
    out = dict(names=NAMES,shift=mu.tolist(),train=seeds,models={})
    for name,s in nested().items():
        d = np.diag(s.T@metric@s)
        G = (s.T@h@s)/np.sqrt(np.outer(d,d))
        smallest = np.linalg.eigvalsh(G).min()
        # Keep the solve positive even on independent replays.
        ridge = max(.04,.075-smallest)
        a = -s@np.linalg.solve(s.T@h@s+ridge*np.diag(d),s.T@b)
        a *= min(1.,.15/np.std(df@a))
        row = dict(coef=a.tolist(),center=mu@a,sd=np.std(df@a),ridge=ridge,min_eigenvalue=smallest,
                   quadratic_change=SCALE*(b@a+.5*a@h@a),terms=s.shape[1])
        out['models'][name] = row
        print(name, row['quadratic_change'],row['sd'],ridge,flush=True)
    Path('followup/models.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')


def changes(f,g,lap,model):
    a = np.array(model['coef'])
    u = np.tanh(f@a-model['center'])
    d = 1-u*u
    v = g@a
    return u,d[:,None]*v,d*(lap@a-2*u*(v*v).sum(1))


if __name__=='__main__':
    train()
