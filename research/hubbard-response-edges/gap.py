"""Does the energy split inside the free shell improve a variance-only error forecast?"""
from pathlib import Path
import numpy as np
import csv,sys
from analyze import save

def analyze(path):
    def load(name):
        with (path/name).open() as f:return list(csv.DictReader(f))
    rows=load('predictions.csv')
    def key(r):return r['graph'],int(r['U'])
    shell={key(r):r for r in load('shell.csv')}
    def column(k):return np.array([float(r[k]) for r in rows])
    train=np.array([r['part']=='train' for r in rows])
    test=~train
    assert train.sum()==81 and test.sum()==84 and len(set(map(key,rows)))==165
    assert not set(r['graph'] for r in rows if r['part']=='train').intersection(r['graph'] for r in rows if r['part']=='test')
    tie=column('free_gap')<1.e-8
    assert np.array_equal(tie,[key(r) in shell for r in rows])
    N=column('N');var=column('K2_var')/N
    err=(column('K2')-column('exact'))/N
    assert np.min(err)>0
    def gain(u,v):
        return np.maximum(0.,np.array([float(r[u])-float(shell[key(r)][v]) if key(r) in shell else 0. for r in rows])/N)
    split=gain('parent','s0')
    two=gain('K2','sK2')
    def fit(*features):
        x=np.stack([np.ones(len(rows)),*features],1)
        b=np.linalg.lstsq(x[train],np.log(err[train]),rcond=None)[0]
        return np.exp(x@b),b
    base,cb=fit(np.log(var))
    flag,cf=fit(np.log(var),tie)
    np.testing.assert_allclose(base,column('pred_variance'),rtol=1.e-7)
    np.testing.assert_allclose(flag,column('pred_open_flag'),rtol=1.e-7)
    preds={'variance':base,'tie':flag,'gap':column('pred_gap'),'full':column('pred_full')}
    # Fixed dimensional choices in hopping units and the same split at every coupling.
    for name,value in [('start',split),('two',two)]:
        preds[name+'_unit']=base+value
        preds[name+'_tie']=flag+value
        for note,seq in [('only',[]),('flag',[tie])]:
            p,b=fit(np.log(var),*seq,np.log1p(value/var))
            preds[name+'_'+note]=p
            print(name,note,b.round(6))
        p,b=fit(np.log(var+value))
        preds[name+'_sum']=p
        print(name,'sum',b.round(6))
    tab=[]
    for name,p in preds.items():
        for kind,i in [('train',train),('all_test',test),('tied_test',test&tie),('closed_test',test&~tie)]:
            diff=abs(np.log(p[i]/err[i]))
            tab.append(dict(model=name,part=kind,n=int(i.sum()),within_factor2=int((diff<=np.log(2)).sum()),
                        median_factor=np.exp(np.median(diff)),mae=abs(p[i]-err[i]).mean(),log_rmse=np.sqrt(np.mean(diff**2))))
        r=tab[-3]
        print(name,r['within_factor2'],round(r['median_factor'],2),round(r['mae']*1000,2),round(r['log_rmse'],2))
    save('gap_models.csv',tab)
    save('gap_cases.csv',[dict(part=r['part'],graph=r['graph'],U=r['U'],err=err[i],start_gain=split[i],two_gain=two[i],
                               **{s:y[i] for s,y in preds.items()}) for i,r in enumerate(rows)])

if __name__=='__main__':
    analyze(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'hubbard-shell-sectors'/'data')
