from pathlib import Path
s=Path('bonds.cpp').read_text()
s=s.replace('double operator()(double u, double V) const {','''const double *extra=nullptr;
    double trial(const State &state,double u,double V) const {
        const Lat &l=state.L;
        double f=1-scale*original.t*u+quadratic*original.s*V;
        if(!extra) return f;
        double y=f*extra[0]+extra[1]+extra[2]*V;
        for(int b=0;b<l.nb;b++){
            int i=l.bi[b],j=l.bj[b];
            double z=.25;
            if(state.spin[i]!=state.spin[j]){
                if(state.spin[i]<0) std::swap(i,j);
                z=-.25+.5*state.ratio(i,j);
            }
            y+=extra[3+b]*z*l.J[b];
        }
        return y;
    }
    double operator()(double u, double V) const {''')
s=s.replace('weight(z1,v)','weight.trial(a,z1,v)').replace('weight(U,V)','weight.trial(s,U,V)')
s=s.replace('double quadratic, double *features) {','double quadratic, double *features, double *extra) {')
s=s.replace('0.,tw[7]},scale,quadratic};','0.,tw[7]},scale,quadratic,extra};')
Path('trial.cpp').write_text(s)
s=Path('draw.py').read_text().replace("'bonds.so'","'trial.so'").replace('dp,d,d,d,dp]','dp,d,d,d,dp,dp]')
s=s.replace('    fn(cell.N','''    fit=json.loads(Path('../fit-'+str(cell.N)+'.json').read_text())
    coef=np.array(fit['fits']['history'][-1]['coef'])
    assert coef.size==15
    extra=np.r_[coef[0],coef[1],coef[-1],coef[2:-1][fit['train']['group']]]
    fn(cell.N''').replace('args.quadratic,features)','args.quadratic,features,extra)')
s=s.replace('    with open(args.out', '''    e0=host=1-ck['t']*(E-ck['m'])+ck['s']*V
    hx=E-ck['t']*(ref-ck['m']*E)+ck['s']*basis
    test=extra[0]*e0+extra[1]+extra[2]*V+features[...,0,:]@extra[3:]
    direct=extra[0]*hx+extra[1]*E+extra[2]*basis+features[...,1,:]@extra[3:]
    err=np.max(abs(direct/F-o[...,4]))
    np.testing.assert_allclose(test,F,rtol=1e-7,atol=1e-6)
    assert err<1e-4
    info['max_local_error']=err
    info['extra']=extra.tolist()
    with open(args.out''').replace('np.savez(f,features=features,bonds=b,info=', 'np.savez(f,baseline=e0/F,bonds=b,info=')
Path('trial.py').write_text(s)
