from pathlib import Path
from fractions import Fraction as F
import json,hashlib
from math import lcm
m=json.loads(Path('moments.json').read_text());pa=json.load(open('../ap16_partial_displacement_rank6_peer/independent-score.json'))
J=int(m['J']);L0=int(pa['L']);K=lcm(J,L0**2);assert K==12610078956637388800
D=2**24;k6=pa['candidate']['k6'];k5=pa['candidate']['k5'];assert pa['candidate']['D']==D and k5==-33250099 and k6==-27696809
NQ=7*int(pa['N']);TQ0=7*int(pa['M0']);TQ1=7*int(pa['M1'])*(K//(L0**2))
N1=int(m['N1']);C0=int(m['cross0']);C1=int(m['cross1']);T10=int(m['self0']);T11=int(m['self1'])
for name in ('q4','B5','B6'):
 for i in (0,1):assert m[f'{name}cross{i}']==m[f'{name}reverse{i}']
assert C0==D*int(m['q4cross0'])+k5*int(m['B5cross0'])+k6*int(m['B6cross0']) and C1==D*int(m['q4cross1'])+k5*int(m['B5cross1'])+k6*int(m['B6cross1'])
C1*=K//J;T11*=K//J
ex=json.load(open('exponent.json'));zl,zu=F(ex['lower']),F(ex['upper']);zh=F(ex['zhat_num'],ex['zhat_den']);assert zh<=zl<zu<zh+F(1,2**48)
def e(N,M0,M1):return sorted(F(M0,8*N)+z*F(M1,4*N*K) for z in (zl,zu))
assert e(NQ,TQ0,TQ1)==[F(pa['exactLower']),F(pa['exactUpper'])]
N0=F(NQ,D*D)
a=(F(TQ0,2)+zh*F(TQ1,K))/(D*D);b=(F(C0,2)+zh*F(C1,K))/D;d=F(T10,2)+zh*F(T11,K)
assert N0>0 and N1>0 and b>0
f=lambda c:b*N0+(d*N0-a*N1)*c-b*N1*c*c
assert f(0)>0 and f(-2**20)<0
lo=-2**44;hi=0
while hi-lo>1:
 mid=(lo+hi)//2;v=f(F(mid,D))
 if v==0:lo=hi=mid;break
 if v<0:lo=mid
 else:hi=mid
if lo==hi:k=lo;midsgn=0
else:
 assert f(F(lo,D))<0<f(F(hi,D))
 v=f(F(lo+hi,2*D));midsgn=(v>0)-(v<0)
 k=lo if v>=0 else hi
assert -2**44<=k<=0
Bsha=hashlib.file_digest(open('B7.tsv','rb'),'sha256').hexdigest()
cand=dict(D=D,k5=k5,k6=k6,k7=k,lo=lo,hi=hi,midpointSign=midsgn,rootLowerSign=str(f(F(lo,D))),rootUpperSign=str(f(F(hi,D))),midpointValue=str(f(F(lo+hi,2*D))),B7_sha=Bsha,parent_B6_sha='3525bbbff0c0449c3847ae92f9254698b7c040647dddf5c8e9f5067f16038f67',parent_q_sha='e4689502a52a8a2446a3d7ca9d79e3c45d733b4a10c5681e6ff0decaffcb1cd8',parent_B5_sha='36cf19854dd730c7c39f124c44d427a0731532a1a9490a361e65f40969a89758')
Path('candidate.json').write_text(json.dumps(cand,indent=2)+'\n')
Path('CANDIDATE.sha256').write_text(hashlib.sha256(Path('candidate.json').read_bytes()).hexdigest()+'  candidate.json\n'+Bsha+'  B7.tsv\n')
# Sole inherited Q6+k7B7, no alternative.
N=NQ+k*k*N1;M0=TQ0+2*k*C0+k*k*T10;M1=TQ1+2*k*C1+k*k*T11
el,eu=e(N,M0,M1);U=-((-eu.numerator*10**12)//eu.denominator)
gain=F(pa['exactLower'])-eu;dg=pa['upperTicks']-U
out=dict(NQ=str(NQ),N1=str(N1),TQ0=str(TQ0),TQ1=str(TQ1),C0=str(C0),C1=str(C1),T10=str(T10),T11=str(T11),N=str(N),M0=str(M0),M1=str(M1),exactLower=str(el),exactUpper=str(eu),upperTicks=U,trueGainLower=str(gain),directedGainTicks=dg,primary=(gain>=F(65,10000) and dg>=6500000000),secondary=(gain>0 and dg>0),J=J,K=K,candidate=cand)
Path('independent-score.json').write_text(json.dumps(out,indent=2)+'\n')
print('exact rank7 B and frozen root',k,'upper',U,'gain',float(gain),'primary',out['primary'],'secondary',out['secondary'])
