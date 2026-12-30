from pathlib import Path
from fractions import Fraction as F
import json
z=Path('audit.log').read_text().splitlines()
def line(p):return next(l.split() for l in z if l.startswith(p+' '))
a=json.load(open('/tmp/ap16_full_rank6/moments.json'))
assert line('B')[3]==a['B5sha'] and line('AB')[2]==a['AB5sha'] and line('B7')[5]==a['B7sha']
prior5=Path('/tmp/ap16_full_rank5_peer/audit.log').read_text().splitlines()
for pref in ['B ','AB ','4 ','5 ','6 ','moments ']:
 old=next(l for l in prior5 if l.startswith(pref))
 new=next(l for l in z if l.startswith(pref))
 assert old==new
corr=json.load(open('/tmp/ap16_m6_selected/correction.json'))
for row,src in zip((l.split() for l in z if l.startswith('AD ')),corr['ranks']):
 _,r,n,e,ss=row
 assert [int(r),int(n),int(e),int(ss)]==[src['rank'],src['rows'],src['expanded'],int(src['moments'][5])]
# Verify exact inherited rank7 B raw/rounding/direct controls and full rank6/7 AB7.
old7=json.load(open('/tmp/ap16_full_rank7/moments.json'));b7=line('B7')
assert list(map(int,b7[6:10]))==[int(old7[k]) for k in ['rawRank7','totalParentResidual','roundingError','roundingWeight']]
for r in [6,7]:
 row=line('AB7 '+str(r));src=old7['ranks'][r-6]
 assert list(map(int,row[2:4]))==[src['rows'],src['expanded']] and list(map(int,row[4:]))==list(map(int,src['moments']))
# Source parent independently matched from rank5 and sparse proofs, plus full rank7 exact bilinears.
p=Path('/tmp/ap16_m6_selected_peer/check.log').read_text().splitlines()[1].split();i=p.index('corrected');N0,M0,S0=map(int,p[i+2:i+5])
full5=Path('/tmp/ap16_full_rank5_peer/audit.log').read_text().splitlines()
g1,g2,h1,h2,s1,s2,cross=map(int,next(l for l in full5 if l.startswith('moments ')).split()[1:]);assert h1==cross
D=65536;k5=-1177;k7=-947
N=D*D*N0+2*D*k5*g1+k5*k5*g2;M=D*D*M0+2*D*k5*h1+k5*k5*h2;S=D*D*S0+2*D*k5*s1+k5*k5*s2
full7=Path('/tmp/ap16_full_rank7_peer/audit.log').read_text().splitlines()
g1,g2,h1,h2,s1,s2,cross=map(int,next(l for l in full7 if l.startswith('rank7moments ')).split()[1:]);assert h1==cross
N2=N+2*k7*g1+k7*k7*g2;M2=M+2*k7*h1+k7*k7*h2;S2=S+2*k7*s1+k7*k7*s2
p6=json.load(open('/tmp/ap16_full_rank6/parent-exact.json'))
# The JSON parent fields may be N/M/S or N2/M2/S2; pin explicitly from parent-exact.txt as well.
txt=Path('/tmp/ap16_full_rank6/parent-exact.txt').read_text().splitlines()
assert [N2,M2,S2]==list(map(int,txt[12:15]))
# Reconstruct retrospective rank6 residual from independently audited rankwise source moments.
res=Path('/tmp/ap16_m5_residual_peer/scatter.log').read_text().splitlines();r6=list(map(int,next(l for l in res if l.startswith('6 ')).split()[3:]));m0,m1,m2,m3,m4,cross=r6
# common 8! factor to previous 7!
x=-32204;y=-1086
qnorm=8*y*y*m2;qa=8*(x*y*m2+y*y*m3);a2=8*(x*x*m2+2*x*y*m3+y*y*m4)
sp=Path('/tmp/ap16_m6_selected_peer/audit.log').read_text().splitlines();d2,dap,qad,dad,apad,ad2=map(int,next(l for l in sp if l.startswith('6 ')).split()[3:])
r5=next(l.split() for l in full5 if l.startswith('6 '));g1,g2,h1,h2,s1,s2,cross=map(int,r5[3:])
Qnorm=D*D*qnorm;QA=D*D*(qa+qad)+D*k5*cross;A2=D*D*(a2+2*apad+ad2)+2*D*k5*s1+k5*k5*s2
r7=next(l.split() for l in reversed(full7) if l.startswith('6 '));g1,g2,h1,h2,s1,s2,cross=map(int,r7[3:])
QA2=QA+k7*cross;A22=A2+2*k7*s1+k7*k7*s2
raw=N2*N2*A22-2*N2*M2*QA2+M2*M2*Qnorm
b6=line('B6');assert [int(b6[1]),int(b6[2]),int(b6[3]),b6[4]]==[21830340,a['B6nonzero'],int(a['maxB6']),a['B6sha']]
assert [int(b6[j]) for j in [5,7,8]]==[int(a[k]) for k in ['rawRank6','roundingError','roundingWeight']]
# Peer printed diagnostic used unchanged prior SQ instead of S2Q; independently reconstruct correct value.
assert int(b6[6])==N2*N2*S-N2*M2*M2
assert N2*N2*S2-N2*M2*M2==int(a['totalParentResidual'])
print('peer cosmetic totalResidual print used prior S; corrected exact Q2 total',N2*N2*S2-N2*M2*M2)
assert raw==int(b6[5])==int(txt[15])
assert int(a["totalParentResidual"])==N2*N2*S2-N2*M2*M2
ab=line('AB6');assert [int(ab[1]),ab[2]]==[int(a['maxAB6']),a['AB6sha']]
last=z.index(' '.join(ab))
for row,src in zip(z[last+1:last+4],a['ranks']):
 r,n,e,*ms=map(int,row.split());assert [r,n,e]==[src['rank'],src['rows'],src['expanded']] and ms==list(map(int,src['moments']))
ms=list(map(int,line('rank6moments')[1:]));assert ms==list(map(int,a['moments']))
g1,g2,h1,h2,s1,s2,cross=ms;assert h1==cross and [g1,g2,h1]==list(map(int,b6[9:]))
def ev(k):
 n=N2+2*k*g1+k*k*g2;h=M2+2*k*h1+k*k*h2;s=S2+2*k*s1+k*k*s2
 assert n>0 and n*s>=h*h;return n,h,s,k
best=None;ties=[]
for k in range(-16384,16385):
 r=ev(k)
 if best is None or r[1]*best[0]<best[1]*r[0]:best=r;ties=[k]
 elif r[1]*best[0]==best[1]*r[0]:
  ties.append(k)
  if (abs(k),k)<(abs(best[3]),best[3]):best=r
assert best[3]==-1197 and ties==[-1197]
n,h,s,k=best;mu=F(h,4*n);v=F(n*s-h*h,16*n*n);pv=F(N2*S2-M2*M2,16*N2*N2);red=1-v/pv
def up(x):x*=10**12;return -((-x).numerator//(-x).denominator)
u=up(mu);gain=up(F(M2,4*N2))-u
assert (u,gain)==(-22554910313674,13048996922);assert gain>=10**10 and red>=F(1,4)
print('B5/AB5/B7/AB7 source controls, Q2 exact inherited M8 and retrospective rank6 raw, B6/AB6 hashes & all21 bilinears match.')
print('unique k',k,'mean',mu,'variance',v,'U ticks',u,'gain ticks',gain,'variance reduction%',float(red*100),'all three gates PASS')
