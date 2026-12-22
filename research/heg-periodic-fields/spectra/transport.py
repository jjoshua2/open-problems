"""Freeze the width-one Gaussian, contrasting coefficient transport with geometry-only projection."""
from tri import *
def target(id):
    r=30 if id.startswith('S') else int(id[1:])
    if id not in ('B75','B100','F34','S40'):return bank('f'+id)[:,::3],r
    if id=='S40':
        r=40;m=Parent('S114')
        p=m.alt.copy();p[:41]=json.load(open('stiffness/data/bare114_40.json'))['params']
        p[41:62]*=r/30;p[64:]*=np.sqrt(r/30)
    elif id=='F34':
        m=Parent('F32');m.s.r=r;p=np.array(result('localF34')['params'])
    else:
        m=Parent('B90');p=np.array(result('qfrozenfollow'+str(r))['params'])
    m.r=r;m.K=5e5/(m.n*r*r)
    key='test'+id
    if (cache/(key+'.npy')).exists():return bank(key),r
    return draw(m,p,key,158000000+r*100,[8,352,2100,5]),r
def experiment(id):
    y,r=target(id);d,n,t=geom(y)
    a=feature(y,r,np.arange(31),triangle if t else channel)
    b,G,c=moments(split(a,0));test=split(a,1);out={}
    for tag,r0 in [('S74',30),('B90',90)]:
        ref=getj('residuals')[tag];v=np.array(ref['coeff']);s=np.sqrt(r/r0);offset=np.array(ref['centerPerParticle'])*n
        full=s*v;mix=full.copy();mix[:10]=v[:10]
        for name,u in [('uniform',full),('split',mix),('fixed',v)]:
            out[tag+name]=one(test,u,c)[1]
            if name=='split':out[tag+'splitNoRecenter']=one(test,u,offset)[1]
    w=fit(G[:30,:30],G[:30,30],.012)
    shape=np.r_[-w,1.]
    fixed=.138*np.sqrt(r)
    own=-b@shape/(shape@G[:,30]+.012*G[30,30])
    out['geometry']=one(test,fixed*shape,c)[1];out['own']=one(test,own*shape,c)[1]
    save('transport'+id,dict(rs=r,n=n,d=d,estimate=own,formula=fixed,models=out))
    print(id,round(own,3),{k:np.round(a['gain'],2).tolist() for k,a in out.items()},flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]:experiment(k)
