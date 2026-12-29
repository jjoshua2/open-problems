"""Change only the sampling density. Save each action to allow paired comparisons."""
from pathlib import Path
s=Path('trial.cpp').read_text()
a='double *features, double *extra) {'
assert s.count(a)==1
s=s.replace(a,'double *features, double *extra, double eta) {')
s=s.replace('double y=direct ? r*f2/F : f2/F/z;', '''double ratio=std::sqrt((f2*f2+eta*(1.+p.R))/(F*F+eta*(1.+o.R)));
                double y=direct ? r*ratio : ratio/z;''')
Path('bridge.cpp').write_text(s)
s=Path('trial.py').read_text().replace("'trial.so'","'bridge.so'").replace('d,d,d,dp,dp]', 'd,d,d,dp,dp,d]').replace('features,extra)','features,extra,args.eta)')
s=s.replace("    p.add_argument('--reference',action='store_true')","    p.add_argument('--eta',type=float,required=True)")
s=s.replace("str(here/('reference.so' if args.reference else 'bridge.so'))", "str(here/'bridge.so')")
s=s.replace("    with open(args.out,'xb') as f:", '''    group=np.eye(12)[fit['train']['group']]
    X=np.concatenate([e0[...,None],np.ones_like(e0[...,None]),features[...,0,:]@group,V[...,None]],axis=2)
    Y=np.concatenate([hx[...,None],E[...,None],features[...,1,:]@group,basis[...,None]],axis=2)
    Z=F**2+args.eta*(1+o[...,1])
    assert np.isfinite(Z).all() and np.min(Z)>0
    X/=np.sqrt(Z)[...,None]
    Y/=np.sqrt(Z)[...,None]
    with open(args.out,'xb') as f:''').replace('np.savez(f,baseline=e0/F,bonds=b,info=', 'np.savez(f,X=X,Y=Y,bonds=b,info=')
s=s.split("    e=o[...,4]/cell.N")[0]+'''    A=X@coef
    B=Y@coef
    print(args.out, 'self-normalized', (A*B).sum()/(A*A).sum()/cell.N,'cpu',info['cpu'],flush=True)


if __name__=='__main__':
'''+s.split("if __name__=='__main__':\n")[1]
Path('bridge.py').write_text(s)
