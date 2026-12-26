"""Collect exact-enumeration tables and re-run the held-out comparisons."""
from learn import *
def collect():
    output=Path('data');output.mkdir(exist_ok=True)
    parts=['train','test']
    hosts=pd.concat([read(p) for p in parts],ignore_index=True)
    hosts[['part','graph','N','per_spin','dimension','U','exact','host','g','identity','parent','K1','K2','F','K2F','deltaF','additional_g','gutz','K2G','time','q','parent_D']].to_csv(output/'factors.csv',index=False)
    # An ARPACK solve with one start need not return all degenerate partners.
    # Use parity-resolved minima rather than the overlap of an arbitrary member.
    base=hosts[hosts.host=='SlaterG'].drop(columns=['gap01','u2_gap','identity','ov','flip','tflip','target_on_zeros','f_on_zeros','K2G','additional_g'])
    model=json.loads(Path('fit.json').read_text())
    learned=apply(base,model)
    learned.to_csv(output/'predictions.csv',index=False)
    check=read('check')
    wide=check.pivot(index=['graph','U'],columns='parity',values='energy').reset_index().rename(columns={1:'even_min',-1:'odd_min'})
    base=base.merge(wide,on=['graph','U'],validate='one_to_one')
    assert len(base)==165 and len(check)==330
    assert np.max(np.abs(np.minimum(base.even_min,base.odd_min)-base.exact))<1e-8
    base['parity_floor_per_site']=np.maximum(0,(base.even_min-base.exact)/base.N)
    base.to_csv(output/'numerical.csv',index=False)
    check.to_csv(output/'parity_checks.csv',index=False)
    results=[]
    for p in parts:
        shell=read(p+'_shell').merge(read(p+'_contract'),on=['graph','U'],validate='one_to_one').merge(read(p+'_alt'),on=['graph','U'],validate='one_to_one')
        s=base[(base.part==p)&(base.free_gap<1e-8)].merge(shell,on=['graph','U'],validate='one_to_one')
        s['keep_both_Path']=np.minimum(s.even_Path,s.odd_Path)
        assert np.max(np.abs(s.c0-s.s0))<1e-8
        for k in ('sK6','sPath','sSplit','cPath','best_product_K6','keep_both_Path'):
            assert (s[k]>=s.exact-1.e-7).all()
        results.append(s)
        print(p,len(s),'best product K6 losses for sPath',s.loc[s.sPath>=s.best_product_K6-1e-8,['graph','U']].values.tolist())
        print('single vs groups med err',[(k,round(np.median((s[k]-s.exact)*1000/s.N),6)) for k in ['K2','K6','path2','best_product_K6','sK2','sSplit','sPath','cPath','keep_both_Path','sK4','sK6']])
        print('matched',sum(abs(s.cPath-s.sPath)<1e-7),sum(abs(s.keep_both_Path-s.sPath)<1e-7))
        print('sPath gains over sSplit',np.median((s.sSplit-s.sPath)/(s.sSplit-s.exact)))
        print('sK2 vs K2',np.median((s.K2-s.sK2)/(s.K2-s.exact)))
        print('K2 and free flag',sum(s.even_min>s.odd_min+1.e-8))
        print('sPath vs best product K6, pct',np.median((s.best_product_K6-s.sPath)/(s.best_product_K6-s.exact)))
        print('whole-shell wins against original K6 and whole-shell K4',sum(s.sPath<s.K6-1e-8),sum(s.sPath<s.sK4-1e-8))
    shell=pd.concat(results,ignore_index=True)
    assert len(shell)==63
    shell.to_csv(output/'shell.csv',index=False)
    print('combined energy cross-check max',np.max(abs(base.exact-np.minimum(base.even_min,base.odd_min))))
    print('parity max residual',check.residual.max())
    describe(learned[learned.part=='test'])
    for p in parts:
        a,b=[hosts.query('part==@p and host==@h').reset_index() for h in ('U2','U2g')]
        assert (a.graph==b.graph).all()
        print(p,'factor med marginal',np.median(a.deltaF),np.median(b.deltaF),'lower in',sum(b.deltaF<a.deltaF))
        print('relative med',np.median((a.K2-a.K2F)/(a.K2-a.exact)),np.median((b.K2-b.K2F)/(b.K2-b.exact)))
if __name__=='__main__':collect()
