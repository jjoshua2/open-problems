"""Direct validation of the first amplitude refit, then a second independent nodal prediction."""
from nodal import *
def run(n,r):
    stem=f'{n}_{r}'
    a=json.loads((dest/('nodes'+stem+'.json')).read_text())
    p=np.array(a['params']);q=np.array(a['amp']['params'])
    z=draw(q,n,r,26200000+r,(16,832),2400)
    np.save(cache/('post'+stem),z)
    v=dict(amp=stats(z),reverse=compare(q,p,n,r,z))
    print(stem,'amp',v['amp'],v['reverse'],flush=True)
    t,v['next']=tangent(n,r,q,z[:8,::2]);u=q+t@basis(q)
    v['held']=compare(q,u,n,r,z[8:]);v['params']=u.tolist()
    print(stem,'nodes2',t,v['held'],flush=True)
    if v['held']['gain'][0]>0:
        y=draw(u,n,r,26500000+r,(16,832),2400)
        v['again']=stats(y);v['back']=compare(u,q,n,r,y)
        print(stem,'new',v['again'],v['back'],flush=True)
        np.save(cache/('postnode'+stem),y)
    (dest/('again'+stem+'.json')).write_text(json.dumps(v,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:run(*map(int,tag.split('_')))
