from learn import *
def run(item):
    g=Gas(*map(int,item.split('_')))
    m=json.load(open(dest/f'fit{item}.json'))['models']
    n=24 if g.d==3 else 16
    x=samples(g)[n:2*n,::2 if g.d==3 else 1].copy()
    t=np.load(cache/f'nref{item}.npy')[x.shape[0]*x.shape[1]:]
    assert max(audit(g))<1.e-5
    c=np.array(m['joint']['c'])
    a={'frozen':m['iter'],'full':m['joint'],'half':dict(c=c*.5),'noiter':dict(c=np.r_[m['pair']['c'][:14],c[14:]])}
    s=score(g,x,t,a)
    print(item,[(k,np.round([*v['gain'],v['ess'],v['flip'],v['maxw']],3).tolist()) for k,v in s.items()],flush=True)
    store('affine'+item,s)
if __name__=='__main__':
    for i in sys.argv[1:]:run(i)
