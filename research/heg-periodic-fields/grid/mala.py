"""Metropolized Langevin on the covering space. Reuse only the bank writer/observables."""
from types import SimpleNamespace
import time, sys
import gas
from plane import np, data, bank, out
from validation import ewald
from run import meanerr


def draw(s, seed, chains, burn, count, step, thin, jitter, *, ramp=True):
    rng = np.random.Generator(np.random.SFC64(seed))
    x = np.stack([rng.permutation(s.grid) for i in range(chains)])
    x[::2,::4] = x[::2,1::4]+.27*rng.normal(size=x[::2,::4].shape)
    x += np.where(np.arange(chains)%2,.27,.19)[:,None,None]*rng.normal(size=x.shape)
    z = s.ev(x)
    records, rates = [], []
    tick = time.monotonic()
    scale = np.where(np.arange(chains)%4<2,.112,.143)[:,None,None]
    start = z[:,0].copy()
    for j in range(-burn,count*thin):
        h = scale*min(1.,.11+1.78*(1+j/burn))
        if ramp and j < -burn//2:
            # Exogenous logarithmic ramp from 1e-5. The second half
            # of warmup and all production use each chain's fixed scale.
            h = scale*10.**(-4*max(0.,-1-2*j/burn))
        if j == -burn//2:
            print("initial", start.round(2), "mid", z[:,0].round(2),flush=True)
        def drift(z):
            a = h*z[:,5:].reshape(x.shape)
            return a/np.sqrt(1+(a*a).sum(2,keepdims=True)/4)
        noise = rng.normal(size=x.shape)
        delta = noise+drift(z)
        y = x+h*delta
        u = s.ev(y)
        reverse = delta+drift(u)
        ratio = 2*(u[:,0]-z[:,0])+.5*np.sum(noise**2-reverse**2,axis=(1,2))
        hit = np.log(rng.random(chains)) < ratio
        x[hit],z[hit] = y[hit],u[hit]
        if j>=0:
            rates.append(hit)
            if (j+1)%thin==0:
                records.append(x.copy())
        if (j+1) in (0,count*thin//2,count*thin):
            print(j+1, time.monotonic()-tick,z[:,0].round(2),flush=True)
    return np.stack(records,1),np.mean(rates,0),None


def main(t, ramp=True):
    key = ('gridMala1' if ramp else 'gridFast1')+str(t)
    a = SimpleNamespace(name=key,spin="gasP",rs=30,n=128,tw=t,chains=12,
                        seed=912000+t*100, count=2048, burn=4000, fit='cap128',
                        step=[.112,.143], leaps=7, jitter=0, legacy=False,
                        algorithm="MALA", thin=7, logRamp=ramp)
    original = gas.sample
    try:
        gas.sample = lambda *args: draw(*args, ramp=ramp)
        gas.measure(a)
    finally:
        gas.sample = original
    x,y = bank('day/'+key)
    d = data(key)
    s = gas.Gas(128,t,'gasP','cap128',30)
    err = []
    for u,v in zip(x,y):
        j = np.argmax(abs(v[:,3]))
        err.append(abs(ewald(s,u[j]) - (v[j,1]-v[j,2])))
    e = y[:,:,1].mean(1).reshape(-1,4)
    d.update(maxAlternateEwald=max(err), stepContrast=meanerr(
        (e[:,:2]-e[:,2:]).ravel()))
    out(key,d)
    assert max(err)<1.e-5


if __name__ == "__main__":
    main(int(sys.argv[1]), "--fast" not in sys.argv)
