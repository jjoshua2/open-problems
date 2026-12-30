from fractions import Fraction as F
import json,hashlib
p='prior-preflight.json'
s=json.load(open(p))['sectors'][2]
phi={int(k):int(v) for k,v in s['phi'].items()};tau={int(k):F(v) for k,v in s['tau'].items()}
T=[F(i,200) for i in [10,33,57,57,33,10]]
a={}
for e in sorted(phi):
 assert e.bit_count()==3
 v=sum((T[j]*F(phi[e^(3<<j)],phi[e]) for j in range(6) if (e>>j)&3 in (1,2)),F(0))
 assert v==-tau[e] and v<F(33,50);a[e]=v
assert len(a)==35
k=max(a,key=a.get);smin=F(53,200);smax=F(59,100);rho=F(49,50);lam=F(-167,500)
dmin=F(9,4)*smin-lam;dmax=F(9,4)*smax-lam
Aconst=F(33,50)+F(57,8)*smax+F(3,10**10)*smax
high=(rho-F(3,8))*7+rho*dmin-F(608,125)
low=F(23,125)-(1-rho)*(7+dmax)
assert Aconst<F(608,125) and high>0 and low>0
o=dict(sourceSHA=hashlib.sha256(open(p,'rb').read()).hexdigest(),maskCount=len(a),electronRatios={str(k):str(v) for k,v in a.items()},maxElectronMask=k,maxElectronRatio=str(a[k]),electronCap='33/50',sMin=str(smin),sMax=str(smax),rho=str(rho),DminAdd=str(dmin),DmaxAdd=str(dmax),AconstantUpper=str(Aconst),AconstantRoundedCap='608/125',highXCutoff='7',highMarginAt7=str(high),lowMarginAt7=str(low))
assert o==json.load(open('algebra.json'))
print('Uniform exterior exact source ratios and rational constants PASS',o['maxElectronRatio'],high,low)
