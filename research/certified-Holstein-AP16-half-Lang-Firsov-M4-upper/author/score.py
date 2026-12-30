from fractions import Fraction as F
import json,math
p=json.load(open('preflight.json'));m=json.load(open('moments.json'));o=json.load(open('overlaps.json'));inc=json.load(open('incumbent.json'))
assert m['L']==o['L'] and m['hopLinks']==p['hopLinks'] and m['phononLinks']==p['phononLinks'] and m['physicalHopLinks']==p['physicalHopLinks'] and m['physicalPhononLinks']==p['physicalPhononLinks']
assert [{k:v for k,v in r.items() if k in ('r','rows','expanded')} for r in m['ranks']]==p['ranks']
N=int(m['N']);M0=int(m['M0']);M1=int(m['M1']);L=int(m['L']);assert N>0 and L>0
x=F(9,16);term=F(1);s=term
for n in range(1,102):
 term*=(-x)/n;s+=term
 if n==100:hi=s
lo=s;assert 0<lo<hi and hi-lo==x**101/math.factorial(101)
a=F(M0,2);b=F(M1,L*L);es=[(a+b*z)/(4*N) for z in (lo,hi)];elo,ehi=min(es),max(es)
u=-((-ehi.numerator*10**12)//ehi.denominator);floor=elo.numerator*10**12//elo.denominator
old=F(inc['E']);oldU=inc['upperTicks'];gain=old-ehi;dg=oldU-u
res=dict(status='pass' if gain>=F(1,100) and dg>=10000000000 else 'material-nonwin',N=str(N),M0=str(M0),M1=str(M1),L=L,exponent='-9/16',expLower=str(lo),expUpper=str(hi),exactLower=str(elo),exactUpper=str(ehi),width=str(ehi-elo),upperTicks=u,floorTicks=floor,upperDisplay=f'{u/1e12:.12f}',trueGainLower=str(gain),trueGainDisplay=float(gain),directedGainTicks=dg,material=bool(gain>=F(1,100) and dg>=10000000000),strictSecondary=bool(gain>0 and dg>0),incumbentRaw=str(old),incumbentUpperTicks=oldU)
json.dump(res,open('score.json','w'),indent=2)
print('Exact full displaced upper',res['upperDisplay'], 'gain lower',res['trueGainDisplay'],res['status'])
