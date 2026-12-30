from pathlib import Path
from fractions import Fraction as F
import numpy as np,json
a=Path('../p36_compact_residual')
z=np.load(a/'ritz-native.npz',allow_pickle=False)
v=[float(x) for x in z['v']]; x=[float(y) for y in z['a']]
assert len(v)==len(x)==15 and max(v,key=abs)>0
s=list(map(int,(a/'scalar-q.txt').read_text().split()))
ratios=[F(y) for y in x]; M=max(map(abs,ratios))
ties=0
for f,h in zip(ratios,s):
 z=f*2**40/M
 k,r=divmod(abs(z.numerator),z.denominator)
 ties+=2*r==z.denominator
 assert h==((-1 if z<0 else 1)*(k+(2*r>=z.denominator)))
assert max(map(abs,s))==2**40
N=list(map(int,Path('projected-N.tsv').read_text().split()))
T=[list(map(int,l.split())) for l in Path('projected-T.tsv').read_text().splitlines()]
assert len(N)==len(T)==15 and all(len(l)==15 for l in T)
assert all(T[i][j]==T[j][i] for i in range(15) for j in range(15))
NN=sum(u*u*n for u,n in zip(s,N)); HH=sum(s[i]*T[i][j]*s[j] for i in range(15) for j in range(15))
assert NN==336896205749528557426073666197481601003598126301251 and HH==-497703906690763868000665058511982316779184228652826384
E=F(HH,36*NN); U=-((-E*10**10)//1)*F(1,10**10)
assert E<=U and U-E<F(1,10**10)
parent=F(-390408960564279644926807316748,36*266945264147128364931076372)
L=F('-41.849568');assert L<=E<parent and E>F('-41.1') and E>F('-41.3')
# Conservative bound on any projected integer sums. Full directed links times 5832*1e24
bound=(4257565994+1347056)*5832*10**24
assert bound<2**127
print(json.dumps(dict(N=NN,H36=HH,E=str(E),upper=str(U),improvement=str(parent-E),improvement_display=float(parent-E),width=str(U-L),primary=False,stretch=False,scalar_exact_ties=ties,projected_abs_sum_bound=bound),indent=2))
