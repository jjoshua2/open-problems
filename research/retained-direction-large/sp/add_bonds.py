"""Extend the original sampler to measure bond-resolved H phi and their H images."""
from pathlib import Path
def replace(old, new):
    global s
    assert s.count(old)==1, old
    s=s.replace(old,new)

s=Path('mix.cpp').read_text()
replace('double local(const State', '''
// Columns 0..nb: H_b phi / phi. Last column: ((H-m)^2 - w)phi / phi.
// Also accumulate H of each column relative to phi, with the very same exchanges.
inline void bonds(const State &s, double scale, double *out) {
    const Lat &l=s.L;
    for(int b=0;b<l.nb;b++){
        int i=l.bi[b],j=l.bj[b];
        double z=.25;
        if(s.spin[i]!=s.spin[j]){
            if(s.spin[i]<0) std::swap(i,j);
            z=-.25+.5*s.ratio(i,j);
        }
        out[b]+=scale*l.J[b]*z;
    }
}
double local(const State''')
replace('double *basis, double *st) {','double *basis, double *st, double *features=nullptr) {')
replace('sw += .5*l.J[b]*r*v;', '''sw += .5*l.J[b]*r*v;
        if(features) bonds(a,.5*l.J[b]*r,features+l.nb);''')
replace('*basis = sw + diag*V;', '''*basis = sw + diag*V;
    if(features){
        bonds(s,1.,features);
        for(int k=0;k<l.nb;k++)features[k+l.nb]+=diag*features[k];
    }''')
replace('double mix, double scale, double quadratic) {','double mix, double scale, double quadratic, double *features) {')
replace('basis+sample,st);','basis+sample,st,features+sample*2*nb);')
Path('bonds.cpp').write_text(s)
s=Path('run.py').read_text()
replace("else 'mix.so'", "else 'bonds.so'")
replace('dp,d,d,d]', 'dp,d,d,d,dp]')
replace('a=np.zeros((C,7))','''a=np.zeros((C,7))
    features=np.zeros((*shape,2,len(b)))''')
replace('basis,args.mix,args.scale,args.quadratic)','basis,args.mix,args.scale,args.quadratic,features)')
replace("    with open(args.out,'xb') as f:",'''    # Check H phi and H^2 phi from independent bond sums on every draw.
    E=o[...,0]
    V=o[...,5]
    F=o[...,3]
    e=np.sum(features[...,0,:],axis=-1)
    e2=np.sum(features[...,1,:],axis=-1)
    ref=V+tw[4]+2*tw[1]*E-tw[1]**2
    err=[np.max(abs((e-E)/F)),np.max(abs((e2-ref)/F))]
    print('basis checks',err,flush=True)
    assert max(err)<1.e-4 and np.isfinite(features).all()
    info['errors']=err
    ck=np.load(str(cell.N)+'.npz')
    np.testing.assert_allclose(ck['f'],raw['f'])
    np.testing.assert_allclose(ck['K'],cells.matrix(str(raw['name'])))
    np.testing.assert_allclose([ck['m'],ck['t'],ck['s'],ck['w']],
                               [tw[1],tw[0]*args.scale,tw[3]*args.quadratic,tw[4]])
    with open(args.out,'xb') as f:''')
replace('np.savez_compressed(f,info=', 'np.savez(f,features=features,bonds=b,info=')
Path('draw.py').write_text(s)
