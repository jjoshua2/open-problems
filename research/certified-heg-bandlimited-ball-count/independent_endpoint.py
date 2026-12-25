from fractions import Fraction as F
import json
from pathlib import Path
D=json.loads(Path('anchors.json').read_text())
tab={(x['d'],F(x['R'])):x for x in D['rows']}
C={2:F('1.106103066708001'),3:F('.898334428208')}
pi=F('3.141592653589793238462643383279')
S=10**12
def exact(k,x):
    return k==str(F(-((-x.numerator*S)//x.denominator),S))
def check(row,d,c,N=None):
    R=F(row[1]); x=tab[d,R]; mu=F(x['mean_lower']); v=(C[d]-F(c))*F(x['factor'])
    assert v>=0
    if N is not None and pi*N<=4*R*R:
        assert row[2:] == ['nontransfer',None,None,None,None]
        return False
    assert row[2]=='ok' and exact(row[3],v)
    k=int(R**d//20);assert row[4]==k
    for i,k in ((5,0),(6,k)):
        expected=F(1) if mu<=k else v/(v+(mu-k)**2/mu**2)
        assert exact(row[i],expected)
    return True
rows=json.loads(Path('finite_results.json').read_text())
src={r['id']:r for r in D['sources']}
aa={r['id']:r for r in D['anchors2']['finite']}
assert len(rows)==500 and len(set((r[0],r[1])for r in rows))==500
eligible=[r for r in rows if check(r,2,aa[r[0]]['c'],src[r[0]]['N'])]
assert len(eligible)==134 and len(set(r[0]for r in eligible))==49
print('FINITE 134 + 366 exact',next(r for r in rows if r[:2]==['HEG2D/triangular_91_P_91_0_40','8']))
rows=json.loads(Path('tdl_results.json').read_text())
aa={f"TDL:2:{r['rs']}:{r['pol']}":r['c'] for r in D['anchors2']['tdl']}
aa['dilute:2:infty:-']='1.106102586708'
for r in D['anchors3']:
    aa[('dilute' if r['rs']=='infty' else 'TDL')+f":3:{r['rs']}:-"]=r['c']
assert len(rows)==256 and len(set((r[0],r[1])for r in rows))==256
for r in rows:
    assert check(r,int(r[0].split(':')[1]),aa[r[0]])
print('TDL240+DILUTE16 all exact')
old=json.loads(Path('nearest-results.json').read_text()); assert [r for r in old if not r.get('id')]==D['anchors3']
print('all11 3D prior anchors PASS')
