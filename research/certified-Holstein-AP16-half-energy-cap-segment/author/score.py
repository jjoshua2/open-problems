import json
from fractions import Fraction as F
p=json.load(open('segment.json'));c=json.load(open('candidate.json'))
if c['status']!='candidate-frozen':json.dump(dict(status=c['status'],reason=c['reason']),open('score.json','w'),indent=2);raise SystemExit(0)
G,T,S=[[[int(x) for x in r] for r in p[k]] for k in ('G','T','S')]
cap=F(p['cap']);v=c['integerCoefficients'];D=c['D'];k=c['k']
assert v==[D*a+k*d for a,d in zip(p['residual']['coeff'],p['delta'])]
def quad(Z):return sum(v[i]*Z[i][j]*v[j] for i in range(6) for j in range(6))
N,M,Sa=map(quad,(G,T,S));assert N>0 and N*Sa-M*M>=0
E=F(M,4*N);V=F(N*Sa-M*M,16*N*N)
assert F(M-4*cap*N,D**2)==F(c['polyAtTick']) and F(c['polyAtTick'])<=0 and F(c['polyAtPrevious'])>0
def upper(e):return -((-e.numerator*10**12)//e.denominator)
u=upper(E);lo=E.numerator*10**12//E.denominator
EO,EE,ER=map(F,[p['old']['E'],p['energy']['E'],p['residual']['E']]);VO,VE,VR=map(F,[p['old']['V'],p['energy']['V'],p['residual']['V']])
e_gate=E<=cap and EO-E>=(EO-EE)/2;v_gate=V<=VO;stretch=V<=F(3,4)*VO
out=dict(status='pass' if e_gate and v_gate else 'material-nonwin',energyCap=str(cap),energyCapUpperTicks=upper(cap),energyGate=e_gate,varianceGate=v_gate,primary=bool(e_gate and v_gate),stretchVariance=stretch,stretch=bool(e_gate and v_gate and stretch),fraction=c['fraction'],integerCoefficients=v,N=str(N),M=str(M),S=str(Sa),E=str(E),V=str(V),E_display=float(E),V_display=float(V),upperTicks=u,floorTicks=lo,gainVsOld=str(EO-E),halfRequired=str((EO-EE)/2),varianceReductionVsOld=str(1-V/VO),varianceReductionVsEnergy=str(1-V/VE),varianceReductionVsResidual=str(1-V/VR),strictBestUpper=u<p['energy']['upperTicks'],strictMinVariance=V<VR)
json.dump(out,open('score.json','w'),indent=2)
print('Sole half-cap physical score',out['E_display'],out['V_display'],'energyGate',e_gate,'varianceGate',v_gate,'stretch',out['stretch'])
