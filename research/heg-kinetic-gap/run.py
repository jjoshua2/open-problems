"""Draw one bank and its local quantities.
python run.py KIND N SEED CHAINS BURN COUNT
KIND  sym    |psi|^2, one-electron and all-electron symmetric moves (new)
      guide  |psi|^2 (c+K q), same moves in blocks, accepted on the guide ratio (new)
      mixed  like guide, plus the original gradient-guided proposals with the guide target (new)
      old    the original gradient-guided bank, same seeds as the wave notes
"""
from cell import *
import time
bank=Path(os.environ.get('BANK',heg.parent/'banks'))
def widths(n):return dict(s1=.75,sall=.05*(74/n)**.5,pall=.1)
def equil(c,chains,seed,burn):
    x=c.start(chains,seed)
    # Short local moves first, so the compressed starts can expand.
    _,_=c.walk(0,seed+1,x[:1],1)
    out,_=c.walk(0,seed+1,x,1,burn=burn//4,s1=.3)
    return c.walk(0,seed+2,out[:,-1],1,burn=burn,**widths(c.n))[0][:,-1]
def main(kind,n,seed,chains,burn,count):
    c=Cell(n);t=time.time();meta={}
    if kind=='old':
        y=draw(c.g,c.c,c.order,seed=seed,burn=burn,thin=4,count=count,chains=chains)
        x=y[:,:,7:].copy();stat=[float(y[:,-1,6].mean())]
    else:
        x0=equil(c,chains,seed,burn)
        if kind in('guide','mixed'):
            v=c.local(x0);mu=float(c.K*np.median(v[...,3]));meta['c']=.2*mu
            how=dict(moves=n//2) if kind=='guide' else dict(moves=n//4,small=4,mala=4)
            x,stat=c.walk(1,seed+3,x0,count,burn=50,guide=.2*mu,**how,**widths(n))
        else:x,stat=c.walk(0,seed+3,x0,count,**widths(n))
        stat=stat.tolist()
    v=c.local(x)
    np.savez(bank/f'{kind}{n}_{seed}.npz',x=x,v=v,c=meta.get('c',0.))
    print(kind,n,seed,x.shape,'accept',np.round(stat,3),'seconds',round(time.time()-t),flush=True)
if __name__=='__main__':main(sys.argv[1],*map(int,sys.argv[2:]))
