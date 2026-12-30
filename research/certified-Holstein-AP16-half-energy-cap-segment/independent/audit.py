from pathlib import Path
from fractions import Fraction as F
import json,hashlib,time,resource
start=time.monotonic()
B=Path('/workspace/scratch/11ceae138d77');A=B/'ap16_coupled_tradeoff'
def sha(p):return hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
def verify(dir_,name,hash_):
 p=dir_/name;assert sha(p)==hash_
 for line in p.read_text().splitlines():
  h,n=line.split(maxsplit=1);assert sha(dir_/n)==h,(dir_,n)
 return p
verify(A,'SHA256SUMS','e2b0c37c23a94975abffde60c74e708500cee69aced458f7200f77605fd2852b')
for line in (A/'input-pins.txt').read_text().splitlines():
 h,p=line.split(maxsplit=1);assert sha(Path(p))==h
for dir_,name,h in [
 (B/'ap16_coupled_residual','SHA256SUMS','95dd6fc4f8d74d1fef20d89de459784b9fdb62486107a305d6261755fd04ff41'),
 (B/'ap16_coupled_peer','FINAL.sha256','d03e5f9255858269848a72d1521c64650bfc2adb29db1540493d1ffee223445e'),
 (B/'ap16_coupled_shift_residual','SHA256SUMS','69f3ffcc748b7b18483f3b2dba46224ed8d578366145510d3535dcf970b9dd8c'),
 (B/'ap16_coupled_shift_residual_peer','SHA256SUMS','587cc9576908556b0790ba2c2c804ebcb753d8aa7145e64c764a682cafc9a8b5')]:verify(dir_,name,h)
assert sha(A/'candidate.json')=='ee21e9743e9ebc249cf8afd0fb51841db4f75a2e5fc02fc44a040eb5f34c01f0'
p=json.load(open(B/'ap16_coupled_peer/peer-pencil.json'))
s=json.load(open(B/'ap16_coupled_shift_residual_peer/independent-gram.json'))
sr=json.load(open(B/'ap16_coupled_shift_residual_peer/independent-result.json'))
for key in ('G','T','S'):assert p[key]==s[key]
G,T,S=([list(map(int,row)) for row in p[k]] for k in ('G','T','S'))
for m in (G,T,S):assert len(m)==6 and all(len(r)==6 for r in m) and m==list(map(list,zip(*m)))
# independent exact symmetric LDL G positivity, not a new contraction.
L=[[F(0) for _ in range(6)] for _ in range(6)];diag=[]
for k in range(6):
 q=F(G[k][k])-sum(L[k][j]**2*diag[j] for j in range(k));assert q>0;diag.append(q);L[k][k]=1
 for i in range(k+1,6):L[i][k]=(G[i][k]-sum(L[i][j]*L[k][j]*diag[j] for j in range(k)))/q
def bil(a,m,b):return sum(a[i]*sum(m[i][j]*b[j] for j in range(6)) for i in range(6))
def score(a):
 N=bil(a,G,a);M=bil(a,T,a);Z=bil(a,S,a);assert N>0 and N*Z>=M*M
 E=F(M,4*N);V=F(N*Z-M*M,16*N*N);u=ceil(E*10**12)
 return dict(N=str(N),M=str(M),S=str(Z),E=str(E),V=str(V),upperTicks=u,floorTicks=(E*10**12).__floor__())
def ceil(x):return -((-x).__floor__())
aE=[1,11523,-5209,-2321,-1626,-1068];aR=[1,707,-1096,-194,461,91];ao=[1,2152,-1483,0,0,0]
old,energy,res=[score(a) for a in (ao,aE,aR)]
for own,prior,a in [(old,p['old'],ao),(energy,p['new'],aE),(res,sr['candidate'],aR)]:
 assert prior['coeff']==a
 for k in ('N','M','S','E','V','upperTicks'):assert own[k]==prior[k],(k,own[k],prior[k])
eo,ee,er=map(F,(old['E'],energy['E'],res['E']));vo,ve,vr=map(F,(old['V'],energy['V'],res['V']))
assert ee<eo<er
cap=(eo+ee)/2;lam=4*cap;d=[e-r for e,r in zip(aE,aR)]
# Use independent bilinear coefficients directly from G,T, without reading authored segment.
fcoef=[F(bil(aR,T,aR))-lam*bil(aR,G,aR),2*(F(bil(aR,T,d))-lam*bil(aR,G,d)),F(bil(d,T,d))-lam*bil(d,G,d)]
def pol(x):return fcoef[0]+x*(fcoef[1]+x*fcoef[2])
assert pol(0)>0>pol(1)
# Opposite endpoint signs and degree≤2 imply unique simple crossing in [0,1].
c=json.load(open(A/'candidate.json'));lo,hi=map(F,c['rootInterval']);D=int(c['D']);k=int(c['k'])
assert c['method']=='isolated outward dyadic' and D==2**40 and 0<lo<hi<1
assert c['bisections']<=256 and hi-lo==F(1,2**c['bisections'])
assert pol(lo)>0>pol(hi)
assert 1<=k<=D and ceil(D*lo)==ceil(D*hi)==k
t=F(k,D);prev=F(k-1,D)
assert pol(t)<=0 and pol(prev)>0 and t==F(c['fraction'])
assert pol(t)==F(c['polyAtTick']) and pol(prev)==F(c['polyAtPrevious'])
b=[D*r+k*x for r,x in zip(aR,d)];assert b==c['integerCoefficients'] and b[0]==D and max(map(abs,b))<2**63
new=score(b);en,vn=map(F,(new['E'],new['V']));gain=eo-en;half=(eo-ee)/2
assert en<=cap and gain>=half
out=dict(G_LDL_pivots=list(map(str,diag)),old=old,energy=energy,residual=res,cap=str(cap),lambdaCap=str(lam),quadratic=list(map(str,fcoef)),endpoint0=str(pol(0)),endpoint1=str(pol(1)),root_interval=[str(lo),str(hi)],k=k,D=D,fraction=str(t),polyAtTick=str(pol(t)),polyAtPrevious=str(pol(prev)),integerCoefficients=b,**new,gainVsOld=str(gain),halfRequired=str(half),energyCapUpperTicks=ceil(cap*10**12),energyGate=en<=cap,varianceGate=vn<=vo,primary=en<=cap and vn<=vo,stretchVariance=vn<=F(3,4)*vo,stretch=en<=cap and vn<=F(3,4)*vo,varianceReductionVsOld=str(1-vn/vo),varianceReductionVsEnergy=str(1-vn/ve),varianceReductionVsResidual=str(1-vn/vr),strictBestUpper=en<ee,strictMinVariance=vn<vr)
Path('independent.json').write_text(json.dumps(out,indent=2)+'\n')
print('all pinned Grams, endpoints, exact candidate interval/ticks, score independent; no root search',new['upperTicks'],float(vn),out['primary'],out['stretch'])
