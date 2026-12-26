"""Verify frozen predictions, compare graph-cluster errors and report the largest misses."""
import numpy as np
import csv

def read(p):
    with open(p,newline='') as f:return list(csv.DictReader(f))
def main():
    a=read('new_forecasts.csv');b=read('new_solutions.csv')
    assert len(a)==len(b)==108
    for r,s in zip(a,b):
        assert all(v==s[k] for k,v in r.items())
        assert abs(float(s['err'])-(float(s['K2'])-float(s['exact']))/float(s['N']))<1.e-12
        assert float(s['s0'])>=float(s['exact'])-1.e-9
    assert len(set(r['graph'] for r in b))==36
    for i in range(0,len(b),3):
        assert len(set(r['graph'] for r in b[i:i+3]))==1
        assert [int(r['U']) for r in b[i:i+3]]==[3,7,13]
    def column(k):return np.array([float(r[k]) for r in b])
    y=column('err'); new=column('start');gap=column('gap')
    print('Matched all forecasts. Max eigen residual',max(column('residual')))
    print('Fixed-count dimensions',min(column('dim')),max(column('dim')))
    print('Paired changes, start minus gap. Percentile intervals from graphs resampled with replacement.')
    r=np.random.default_rng(4244)
    j=r.integers(0,36,size=(20000,36))
    def boot(fn):
        d=(fn(new)-fn(gap)).reshape(-1,3).mean(-1)
        print('mean',d.mean(),'95% interval',np.quantile(d[j].mean(1),[.025,.975]))
    boot(lambda p:abs(p-y))
    boot(lambda p:(abs(np.log(p/y))<=np.log(2)).astype(float))
    boot(lambda p:np.log(p/y)**2)
    for tag in ['gap','start','hybrid']:
        f=column(tag)
        print('Worst forecasts for',tag)
        for k in np.argsort(abs(np.log(f/y)))[-4:][::-1]:
            print(b[k]['graph'],b[k]['U'],'predicted',f[k],'observed',y[k],'ratio',f[k]/y[k])
if __name__=='__main__':main()
