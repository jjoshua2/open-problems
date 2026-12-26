"""Fast checks of the archived numerical tables. No Hamiltonians are solved here."""
from pathlib import Path
import csv,json,math
from statistics import median
from fractions import Fraction as F

def read(p):
    with open(p) as f: return list(csv.DictReader(f))
def key(r):return r['graph'],int(r['U'])
def value(r,col):return float(r[col])
def lower(x,a,b):return sum(value(r,a)<value(r,b)-1e-8 for r in x)
def main():
    if not __debug__:raise RuntimeError("Assertions required")
    rows=read('data/numerical.csv')
    assert len({key(r) for r in rows})==len(rows)==165
    dev,test=[{r['graph'] for r in rows if r['part']==k} for k in ('train','test')]
    assert len(dev)==27 and len(test)==28 and not dev.intersection(test)
    chk=read('data/parity_checks.csv')
    assert len(chk)==330
    energies={(key(r),int(r['parity'])):float(r['energy']) for r in chk}
    assert len(energies)==330
    for r in rows:
        e=min(energies[key(r),p] for p in (1,-1))
        assert abs(e-float(r['exact']))<1e-8
        for col in ('K6','path2','end2','K2F'):assert float(r[col])>=e-1e-7
    s=[r for r in read('data/shell.csv') if r['part']=='test']
    assert len(s)==36 and len({r['graph'] for r in s})==12
    assert lower(s,'odd_min','even_min')==15
    assert lower([r for r in rows if r['part']=='test' and float(r['free_gap'])>1e-8],'odd_min','even_min')==0
    assert lower(s,'sPath','K6')==35
    assert lower(s,'sPath','sK4')==2
    print('Wins over optimized discrete product + 6 steps')
    for col in ('K2','K6','sK2','sSplit','sPath','sK4'):
        print(col,lower(s,col,'best_product_K6'))
    # This last control depends on the particular one-particle basis.
    def fraction(r):return (float(r['K2'])-float(r['sK2']))/(float(r['K2'])-float(r['exact']))
    assert .98<median(map(fraction,s))<.99
    fit=json.loads(Path('fit.json').read_text())
    z=[r for r in read('data/predictions.csv') if r['part']=='test']
    assert len(z)==84
    hits=[]
    for name in ['variance','open_flag','gap']:
        count=0
        for r in z:
            e=(float(r['K2'])-float(r['exact']))/float(r['N'])
            g=float(r['free_gap'])
            x=[1,math.log(float(r['K2_var'])/float(r['N'])),float(g<1e-8),math.log(max(.1,g))]
            pred=math.exp(sum(a*b for a,b in zip(x,fit['coeff'][name])))
            assert abs(pred-float(r['pred_'+name]))<1e-9
            count+=int(e/2<=pred<=2*e)
        hits.append(count)
    assert hits==[43,63,66],hits
    print('Error predictions within a factor of two',hits)
    cert=json.loads(Path('sector_certificate.json').read_text())
    assert list(map(F,cert['unique_transition']))==[F('3.74269746901'),F('3.74269746902')]
    zs=[r for r in read('sector_replay.csv') if float(r['U'])==8 and int(r['step'])==8]
    er={r['seed']:float(r['err_per_site']) for r in zs}
    assert 43030<er['constant_g2.25']/er['odd']<43050
    assert max(float(r['max_error']) for r in read('amplitudes.csv'))<2e-10
    print('Table checks passed.')
if __name__=='__main__':main()
