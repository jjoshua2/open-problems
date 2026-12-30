import json
from fractions import Fraction as F
from pathlib import Path
z=Path('audit.log').read_text().splitlines()
s=json.load(open('/tmp/ap16_m6_selected/selection-receipt.json')); c=json.load(open('/tmp/ap16_m6_selected/correction.json'))
sel=z[3].split();assert sel[0]=='selection'
assert list(map(int,sel[1:]))==[s[k] if isinstance(s[k],int) else int(s[k]) for k in ['rank7Rows','expanded','nonzero','selected','maxAbsBase','scoreTotal','scoreCaptured']]
reach=z[4].split();assert reach[0]=='reachable'
assert int(reach[1])==c['reachableRows'];assert int(reach[3])==c['maxAbsDelta'];assert int(reach[5])==c['maxAbsAdelta']
for line,r in zip(z[5:8],c['ranks']):
 k,n,e,*ms=map(int,line.split());assert [k,n,e]==[r['rank'],r['rows'],r['expanded']]
 assert ms==list(map(int,r['moments']))
co=list(map(int,z[8].split()[1:]));assert co==list(map(int,c['corrections'])) and co[1]==co[2]
# Use independently audited unweighted parent five moments; parent exact on 7! metric, convert to 8!.
peer=Path('/tmp/ap16_m5_residual_peer/scatter.log').read_text().splitlines()
m0,m1,m2,m3,m4,cross=map(int,next(l for l in peer if l.startswith('total ')).split()[1:]);assert cross==m2
x=-32204;y=-1086
N0=8*(x*x*m0+2*x*y*m1+y*y*m2)
M0=8*(x*x*m1+2*x*y*m2+y*y*m3)
S0=8*(x*x*m2+2*x*y*m3+y*y*m4)
p=json.load(open('/tmp/ap16_m6_selected/parent-exact.json'));assert [N0,M0,S0]==[int(p[k]) for k in ['N8','M8','S8']]
N=N0+co[0];M=M0+2*co[1]+co[3];S=S0+2*co[4]+co[5];assert [N,M,S]==[int(c[k]) for k in ['N','M','S']]
mu=F(M,4*N);v=F(N*S-M*M,16*N*N);Scl=10**12
def up(a):a*=Scl;return -((-a).numerator//(-a).denominator)
u=up(mu);gain=-22517597625191-u
pvar=F(S0*N0-M0*M0,16*N0*N0);red=1-v/pvar
assert (u,gain)==(-22518351230264,753605073)
assert gain<5*10**9 and red>0 and red<F(1,4)
print('all selection rows exact; full rank6/7/8 reach corrections and cross identity match; inherited full M7 verified independent')
print('parent NMS',N0,M0,S0,'corrected NMS',N,M,S,'mean',mu,'variance',v,'U ticks',u,'gain ticks',gain,'variance reduction',red,'percent',float(red*100))
print('energy NONWIN; no-higher variance PASS; 25% stretch NONWIN; no pole/lower')
