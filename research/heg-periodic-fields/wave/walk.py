from check import *
for old,seed in [(True,351000),(False,361000),(False,371000),(True,381000)]:
    g,c,o,s=init('14_90')
    if old:c,o=old3(90),0
    fn=Fast(g,c,o,s)
    x=np.load(cache/'wave14_90.npy')[:12,0,7:]
    if old:ref=g.draw(x=x,trial=forecast(14,90)['primary'],spec=s)
    else:ref=draw(g,c,o,x=x,spec=s)
    err=abs(fn(x)-ref[:,0]).max()
    assert err<1.e-8,err
    start=time.time()
    x,t=fn.walk(seed)
    np.save(cache/f'rw{seed}',x)
    print(seed,t,err,round(time.time()-start,2),flush=True)
    save(f'walk{seed}',dict(seed=seed,old=old,step=t[0],accept=t[1],err=err))
