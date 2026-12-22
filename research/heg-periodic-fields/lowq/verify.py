from kernels import *
import portable
def record(a,tag):
    t=read('step'+a.id) if tag.startswith('slope') else read('fit'+a.id)['coupled' if a.n==54 else 'big']
    p=t['t'];g,r,b,x,y,z=[p[a.idx[k]] for k in ['G','R','P30','GR','GP','RP']]
    w=[[g,x/2,y/2],[x/2,r,z/2],[y/2,z/2,b]]
    l=a.l if a.n==54 else a.nb
    return dict(dimension=a.d,n=a.n,coeff=p[:30],offset=t['offset'],W=w,bands=a.bands[:l],charge=p[a.col:a.col+l],spin=[0.]*l)
def verify(a,tag):
    rec=portable.weights(tag);f=portable.factor(rec);y=bank(tag)[0,:5]
    x=y[:,7:].reshape(-1,a.n,a.d);t=read('step'+a.id) if tag.startswith('slope') else read('fit'+a.id)[read(tag)['key']]
    out=dict(outer=max(abs(np.arcsinh(a.source(x)[:,:,0]@t['t']+t['offset'])-[f(u) for u in x])))
    if a.d==2:
        sl=portable.make_square(a.n,stepped=tag.startswith('slope'))
        b,c=np.array([sl(t*a.r) for t in x]).T
        assert np.all(b==y[:,1])
        out['full']=max(abs(c-y[:,0]))
        t=x[0].copy();t[[1,4]]=t[[4,1]];t[8,0]+=2*np.pi/a.k
        b1,c1=sl(a.r*t);assert b1==-b[0];out['swapPeriod']=abs(c1-c[0])
    rng=np.random.default_rng(187100+a.n)
    t=x[0].copy();h=portable.Cache(t,rec);err0=0.;old=f(t)
    for j in range(180):
        i=rng.integers(a.n);q=t.copy();q[i]+=rng.normal(size=a.d)*(.35 if j%6 else 5.)
        new=f(q);go=j%4!=2;err0=max(err0,abs(h.move(i,q[i],go)-(new-old)))
        if go:t,old=q,new
        err0=max(err0,abs(np.arcsinh(h.raw)-old))
    out['cache']=err0
    assert max(out.values())<1.e-7,out
    print(tag,out,flush=True);return out
if __name__=='__main__':
    cases={'mix'+id:setup_case(id) for id in ['S74','S114','B90']}
    cases.update({'slope'+id:cases['mix'+id] for id in ['S114','B90']})
    Path('lowq/weights.json').write_text(json.dumps({tag:record(a,tag) for tag,a in cases.items()},indent=1)+'\n')
    write('portable',{k:verify(a,k) for k,a in cases.items()})
