from common import *
donors={'49_10':'57_10','81_10':'57_10','98_10':'114_10','98_20':'74_20'}
def target(item):
    n,r=map(int,item.split('_'))
    a,b=((37,57) if n==49 else (57,113)) if n%2 else (74,114)
    g=Large(a,r)
    g.p[32:40]=np.sqrt(r/10)*((b-n)*Large(a,10).p[32:40]+(n-a)*Large(b,10).p[32:40])/(b-a)
    g.n=n;g.u=n if n%2 else n//2;g.L=np.sqrt(np.pi*n)
    assert sum(i*i+j*j<=16+(9 if n==81 else 0) for i in range(-6,7) for j in range(-6,7))==g.u
    return g
if __name__=='__main__':
 for item in donors:
    g=target(item)
    for seed,m,h in [(411000,16,256),(421000,24,512)]:
        t=time.time()
        y=g.draw(seed=seed,chains=m,count=h,burn=1000)
        np.save(cache/f'new{item}_{seed}',y)
        print(item,seed,round(time.time()-t,1),se(y[:,:,5]),rhat(y[:,:,0]),flush=True)
