from pathlib import Path
from fractions import Fraction as F
import json,hashlib
m=json.loads(Path('moments.json').read_text())
parent=json.load(open('../ap16_partial_displacement_m4_peer/independent-score.json'))
L=int(m['L']);L0=int(parent['L']);assert L%L0==0
N0=5*int(parent['N']);T00_0=5*int(parent['M0']);T00_1=5*int(parent['M1'])*(L//L0)**2
N1=int(m['N1']);T01_0=int(m['cross0']);T01_1=int(m['cross1']);T11_0=int(m['self0']);T11_1=int(m['self1'])
assert T01_0==int(m['reverse0']) and T01_1==int(m['reverse1'])
ex=json.load(open('exponent.json'));zl,zu=F(ex['lower']),F(ex['upper']);zh=F(ex['zhat_num'],ex['zhat_den']);assert zh<=zl<zu<zh+F(1,2**48)
# Verify exact scaled parent physical Rayleigh lower and upper from older independent peer values.
def e(N,M0,M1):
 return sorted(F(M0,8*N)+z*F(M1,4*N*L*L) for z in (zl,zu))
assert e(N0,T00_0,T00_1)==[F(parent['exactLower']),F(parent['exactUpper'])]
a=F(T00_0,2)+zh*F(T00_1,L*L);b=F(T01_0,2)+zh*F(T01_1,L*L);d=F(T11_0,2)+zh*F(T11_1,L*L)
assert N0>0 and N1>0 and b>0
f=lambda c:b*N0+(d*N0-a*N1)*c-b*N1*c*c
assert f(0)>0 and f(-2**20)<0
D=2**24;lo=-2**44;hi=0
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
Bsha=hashlib.file_digest(open('B.tsv','rb'),'sha256').hexdigest()
cand=dict(D=D,k=k,lo=lo,hi=hi,midpointSign=midsgn,B_sha=Bsha,parent_q_sha='e4689502a52a8a2446a3d7ca9d79e3c45d733b4a10c5681e6ff0decaffcb1cd8')
Path('candidate.json').write_text(json.dumps(cand,indent=2)+'\n')
# Independent frozen algebraic coefficient before true Weyl score.
Path('CANDIDATE.sha256').write_text(hashlib.sha256(Path('candidate.json').read_bytes()).hexdigest()+'  candidate.json\n'+Bsha+'  B.tsv\n')
N=D*D*N0+k*k*N1;M0=D*D*T00_0+2*D*k*T01_0+k*k*T11_0;M1=D*D*T00_1+2*D*k*T01_1+k*k*T11_1
el,eu=e(N,M0,M1);U=-((-eu.numerator*10**12)//eu.denominator)
gain=F(parent['exactLower'])-eu;dg=parent['upperTicks']-U
out=dict(N0=str(N0),N1=str(N1),T00_0=str(T00_0),T00_1=str(T00_1),T01_0=str(T01_0),T01_1=str(T01_1),T11_0=str(T11_0),T11_1=str(T11_1),N=str(N),M0=str(M0),M1=str(M1),exactLower=str(el),exactUpper=str(eu),upperTicks=U,trueGainLower=str(gain),directedGainTicks=dg,primary=(gain>=F(1,100) and dg>=10**10),secondary=(gain>0 and dg>0),L=L,candidate=cand)
Path('independent-score.json').write_text(json.dumps(out,indent=2)+'\n')
print('exact rank5 B and frozen stationary root',k,'upper',U,'gain',float(gain),'primary',out['primary'],'secondary',out['secondary'])
