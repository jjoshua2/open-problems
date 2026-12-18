from checknode import *
def interpolate(r):
    a,b=(30,60) if r<60 else (60,90)
    return ((b-r)*weights(f'14_{a}')+(r-a)*weights(f'14_{b}'))/(b-a)
def run(item):
    g=Gas(*map(int,item.split('_')))
    if g.r==30:
        c=weights('26_30' if g.n==14 else '14_30')
        m=dict(swap=c,bf=np.r_[c[:14],zero[14:]],paired=np.r_[zero[:14],c[14:]],local=weights(item))
        x=samples(g)[-24:,::2] if g.n==14 else samples(g)[16:]
    else:
        near=30 if g.r==40 else 60 if g.r==70 else 90
        c=interpolate(g.r)
        m=dict(inter=c,near=weights(f'14_{near}'),bf=np.r_[c[:14],zero[14:]],paired=np.r_[zero[:14],c[14:]])
        x=samples(g)[:,::4]
    m['one']=np.r_[zero[:14],-.03,0.,0.]
    m['vpair']=np.r_[c[:14],-.03,0.,0.]
    t=ref(g,x)
    a=score(g,x,t,{k:{'c':v} for k,v in m.items()})
    print(item,[(k,np.round([*z['gain'],z['ess'],z['maxw']],3).tolist()) for k,z in a.items()],flush=True)
    store('transfer'+item,a)
if __name__=='__main__':
    for i in sys.argv[1:]:run(i)
