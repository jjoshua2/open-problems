import json
from fractions import Fraction as F
p=json.load(open('shift-gram.json'));q=json.load(open('candidate.json'))
if q['status']!='candidate-frozen':
 json.dump(dict(status=q['status'],reason=q['reason']),open('score.json','w'),indent=2)
 print(q['status'],q['reason']);raise SystemExit(0)
G,T,S,R=[[[int(x) for x in r] for r in p[k]] for k in ('G','T','S','R')]
P,Q=int(p['P']),int(p['Q']);ref=F(P,4*Q)
def calc(a):
 def quad(Z):return sum(a[i]*Z[i][j]*a[j] for i in range(6) for j in range(6))
 N,M,Sa,Ra=map(quad,(G,T,S,R));assert N>0 and N*Sa-M*M>=0 and Ra>=0
 E=F(M,4*N);V=F(N*Sa-M*M,16*N*N);obj=F(Ra,Q*Q*N);assert obj==16*(V+(E-ref)**2)
 U=-((-E.numerator*10**12)//E.denominator);lo=E.numerator*10**12//E.denominator
 return dict(coeff=a,N=str(N),M=str(M),S=str(Sa),R=str(Ra),E=str(E),V=str(V),objective=str(obj),E_display=float(E),V_display=float(V),objective_display=float(obj),upperTicks=U,floorTicks=lo)
old=calc(p['old']['coeff']);refc=calc(p['reference']['coeff'])
for k in ('N','M','S','E','V','upperTicks'):assert old[k]==p['old'][k] and refc[k]==p['reference'][k]
c=calc(q['coeff']);E,V=F(c['E']),F(c['V']);oldE,oldV=F(old['E']),F(old['V']);refE,refV=F(refc['E']),F(refc['V'])
energy=E<=oldE and c['upperTicks']<=old['upperTicks'];vgate=V<=F(3,4)*refV
gain=oldE-E;prior=oldE-refE;dg=old['upperTicks']-c['upperTicks'];priorDG=old['upperTicks']-refc['upperTicks']
stretchV=V<=oldV;stretchE=gain>=prior/2 and dg>=(priorDG+1)//2
res=dict(status='pass' if energy and vgate else 'material-nonwin',candidate=c,old=old,reference=refc,energyGate=energy,varianceGate=vgate,primary=bool(energy and vgate),stretchVariance=stretchV,stretchEnergy=stretchE,stretch=bool(energy and vgate and stretchV and stretchE),exactGainVsOld=str(gain),directedGainVsOldTicks=dg,varianceReductionVsReference=str(1-V/refV),strictBestUpper=c['upperTicks']<refc['upperTicks'],lower=p['known_lower'])
json.dump(res,open('score.json','w'),indent=2)
print('sole shifted physical result',c['E_display'],c['V_display'],'energyGate',energy,'varianceGate',vgate,'stretch',res['stretch'])
