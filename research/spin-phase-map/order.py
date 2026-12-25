"""Order a pair state already has: mean of every bond, averaged only over the translations its pair function was built with.  python order.py count state..."""
import sys, numpy as np, itertools, vmcgap, wrongphase as w, pair, opt
def bonds(name,count,chains=32):
    base=name.removesuffix('+F'); c,ext,nb=vmcgap.load(base); s,anti,hr,dg,q=w.samples(c,count,chains,tw=w.factor(name,c)); z=np.load(w.D+base+'.npz') if not base.startswith(('dirac','pairs/')) else None
    sup=tuple(int(v) for v in z['sup']) if z is not None else (1,)*len(ext); cells=list(itertools.product(*map(range,ext))); ix={x:i for i,x in enumerate(cells)}
    red=lambda i,d:ix[tuple((np.array(cells[i//nb])+d)%ext)]*nb+i%nb; look={tuple(sorted((int(a),int(b)))):t for t,(a,b) in enumerate(zip(c.bi,c.bj))}; grp={}
    for t,(a,b) in enumerate(zip(c.bi,c.bj)): 
        o=[look[tuple(sorted((red(int(a),np.array(d)),red(int(b),np.array(d)))))] for d in itertools.product(*(range(0,e,u) for e,u in zip(ext,sup)))]; grp.setdefault(min(o),sorted(set(o)))
    B=q.reshape(chains,-1,q.shape[1]).mean(1); return c,ext,nb,sup,{k:(B[:,v].mean(),B[:,v].mean(1).std(ddof=1)/chains**.5,len(v)) for k,v in grp.items()},(dg+hr.sum(1)).mean()/c.N
if __name__=='__main__':
    for n in sys.argv[2:]:
        c,ext,nb,sup,g,e=bonds(n,int(sys.argv[1])); o=sorted(g.items(),key=lambda t:t[1][0]); print(n,c.N,f'e={e:.5f} supercell {sup}, {len(o)} bond classes')
        if n.startswith('pyro'):
            up=lambda k:c.bi[k]//4==c.bj[k]//4; print('  ',' '.join(f"{'up' if up(k) else 'dn'}{sorted((int(c.bi[k]%4),int(c.bj[k]%4)))}:{v[0]:+.3f}" for k,v in o),'typical error',round(np.mean([v[1] for k,v in o]),4)); print('   up tetrahedra',round(sum(v[0] for k,v in o if up(k)),3),'down',round(sum(v[0] for k,v in o if not up(k)),3))
        else: print('  ',np.array([v[0] for k,v in o]).round(3),'typical error',round(np.mean([v[1] for k,v in o]),4))
