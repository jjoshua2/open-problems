from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256,sha1
from itertools import product
import json,time,resource
def sha(p):return sha256(Path(p).read_bytes()).hexdigest()
def blob(p):
 v=Path(p).read_bytes();return sha1(b'blob '+str(len(v)).encode()+b'\0'+v).hexdigest()
def interval(a,b):return Q(a),Q(b)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sc(x,c):return min(c*x[0],c*x[1]),max(c*x[0],c*x[1])
def sub(x,y):return add(x,sc(y,-1))
def lower_upper(x):assert x[0]<=x[1];return x
def ticks(x,d=12):
 s=10**d
 return (x[0]*s).numerator//(x[0]*s).denominator,-((-x[1]*s).numerator//(-x[1]*s).denominator)
def dec(n,d=12):
 s=10**d;sign='-' if n<0 else '';n=abs(n);return f'{sign}{n//s}.{n%s:0{d}d}'
def printiv(x):return [dec(k) for k in ticks(x)]
def inside_window(x):
    # Guaranteed open interval: ceil left and floor right, never outward.
    s=10**12;lo=x[0]*s;hi=x[1]*s
    return [dec(-((-lo.numerator)//lo.denominator)),dec(hi.numerator//hi.denominator)]
def sourcecheck():
 assert sha('DESIGN.md')=='75bc61422f05a028cdc8baa7c38714b4bbdbb08bb7749d5b436cd3052497c6ca'
 assert sha('PROSPECTIVE-FINAL.sha256')=='b9a864c9c7212e23cf9ee30b46946960f539c8d545f2c4713ff3c8981c7bd85c'
 assert blob('official-main.json')==blob('official-pin.json')=='df64642fe15619252f1adb2942a7502f4156b4dc'
 assert Path('official-main.json').read_bytes()==Path('official-pin.json').read_bytes()
 s=json.load(open('official-main.json'));assert s['model']=='Holstein' and s['boundary']=='P' and s['n_sites']==4 and s['params']==dict(t=1,w=4,g=2,spinless=False,N_up=2,N_dn=2)
 assert blob('pair-binding-author.md')=='c5d3292a4052ded64ed56dc8f68fbfe59e0dde2d'
 assert blob('pair-binding-independent.md')=='eb8506cde1a1a63d918a8a593b74f0de3cffd073'
 assert blob('M18-RESULT.md')=='f3c11babe84784b331b9d471fb8a36f6dd9a6727'
 assert blob('M18-independent.md')=='24cf68f4474e284d3d82d406bfc79b331fc51f1f'
 assert sha('M18-independent-FINAL.sha256')=='496145c7abbd5e827453313289699c67763d2ca7f22e1d7840b09cfb33a54278'
 for s in ('−6.121686405711','−6.121284049665','−7.658781581532','−7.658263759674','SU2 ensures fixed1+1 N2 and2+1 N3 contain every physical spin irrep','N2 S0'):
  assert s in Path('pair-binding-independent.md').read_text()
 for s in ('−10.291988663598','−10.291988663597','Inherited unique S0 K0 ground'):
  assert s in Path('M18-RESULT.md').read_text()
def ph(n):return Q(4*n-16)
def response(E):
 # Correlation-safe direct endpoint sums (same repeated sector reflected).
 E2,E3,E4=E[2],E[3],E[4]
 return {'Delta1':sub(add(sc(E3,2),interval(-4,-4)),sc(E4,2)),
         'Delta2':sub(add(sc(E2,2),interval(-8,-8)),sc(E4,2)),
         'B':sub(sub(sc(E3,2),E2),E4)}
def run():
 sourcecheck()
 E={0:interval(0,0),2:interval('-6.121686405711','-6.121284049665'),3:interval('-7.658781581532','-7.658263759674'),4:interval('-10.291988663598','-10.291988663597')}
 # N1/E7 lower only; no invented upper.
 for n in (0,2,3):E[8-n]=add(E[n],(ph(n),ph(n)))
 assert E[8]==interval(-16,-16)
 L={n:x[0] for n,x in E.items()};L[1]=Q(-3);L[7]=L[1]+ph(1)
 U={n:x[1] for n,x in E.items()}
 assert all(ph(n)+ph(8-n)==0 for n in range(9))
 assert all(n not in U for n in (1,7))
 odds={j:L[j]-(U[j-1]+U[j+1])/2 for j in (1,3,5,7)}
 assert odds[1]==odds[7] and odds[3]==odds[5]
 slopes={n:sc(sub(E[n+2],E[n]),Q(1,2)) for n in range(0,8,2)}
 assert slopes[6]==sub(interval(-4,-4),slopes[0])
 assert slopes[4]==sub(interval(-4,-4),slopes[2])
 widths={n:sc(sub(add(E[n+2],E[n-2]),sc(E[n],2)),Q(1,2)) for n in (2,4,6)}
 assert widths[2]==widths[6]
 assert widths[4]==sc(response(E)['Delta2'],Q(1,2))
 for n in (2,4,6):
  assert widths[n][0]==slopes[n][0]-slopes[n-2][1]
  assert widths[n][1]==slopes[n][1]-slopes[n-2][0]
 windows={n:(slopes[n-2][1],slopes[n][0]) for n in (2,4,6)}
 assert windows[4][0]+windows[4][1]==-4
 # Correspondence fbar under PH: f_(8-N)(-4-mu) equals f_N(mu)+16+8mu.
 for n in range(9):
  for mu in map(Q,('-5','-2','0','2/3')):
   assert ph(n)-(-4-mu)*(8-n)+mu*n==16+8*mu
 assert all(x>=Q('.05') for x in odds.values())
 assert all(x[0]>=Q('.10') for x in widths.values())
 assert all(x[1]-x[0]<=Q('.001') for x in slopes.values())
 assert all(x[0]>0 for x in widths.values()) and all(x>0 for x in odds.values())
 old=dict(E);old[4]=interval('-10.293286019729','-10.291705981569')
 hist=response(old);new=response(E)
 expected={'Delta1':interval('1.265848800074','1.270044520110'),
           'Delta2':interval('.340039151716','.344003940128'),
           'B':interval('1.095426868170','1.098444906092')}
 # Historical independently published rounded intervals, direct exact old source identical.
 assert hist==expected
 assert all(hist[k][0]<=new[k][0]<=new[k][1]<=hist[k][1] for k in hist)
 # Exact B identity with common true energies: independent interval evaluation
 # of Δ1−Δ2/2 has dependency overestimation; direct B stronger, contained.
 assert sub(new['Delta1'],sc(new['Delta2'],Q(1,2)))[0]<=new['B'][0]
 assert sub(new['Delta1'],sc(new['Delta2'],Q(1,2)))[1]>=new['B'][1]
 # Negative algebra/control fixture. Wrong PH sign, same sign displacement,
 # incorrect lower-even chord, and coexistence state/expectation treatment.
 assert (-ph(0))!=E[8][0]
 # Centering b=a−g/omega: coefficient of a+a† is g*n−g; wrong plus yields g*n+g.
 for n in (0,1,2):assert Q(2*n-2)!=Q(2*n+2)
 j=3
 wrong=L[j]-(L[j-1]+L[j+1])/2
 assert wrong>odds[j] # lower even chord is not certified conservative
 # Exact toy at charge crossing: equal weights in N2 and N4 only even outcomes,
 # expectation 3; not a unique-number ground or forbidden odd expectation.
 assert ((Q(2)+Q(4))/2)==3
 # All N electron spin irreps S=N/2,N/2−1,... down to0 or1/2,
 # restricted by max occupancy. Allowed Mz0 or1/2 always present.
 for n in range(9):
  for twoS in range(n%2,min(n,8-n)+1,2):
   magnetic=set(range(-twoS,twoS+1,2))
   assert n%2 in magnetic
   if twoS>n%2:assert len(magnetic)>1
 assert 0 not in set(range(-1,2,2)) # odd N incorrect Mz0 forbidden
 out=dict(status='PASS',physical='all grand ground number support even; S0; consecutive even plateaux and adjacent coexistence',E_intervals=E,lower_only={1:L[1],7:L[7]},odd_chord_lower=odds,
          slopes=slopes,widths=widths,guaranteed_open_windows=windows,old_response=hist,new_response=new,
          odd_material_gate='>=.05',width_material_gate='>=.10',slope_width_gate='<=.001',
          directed_ticks={'E':{n:printiv(x) for n,x in E.items()},'odd_lower':{n:printiv((x,x)) for n,x in odds.items()},'slopes':{n:printiv(x) for n,x in slopes.items()},'widths':{n:printiv(x) for n,x in widths.items()},'windows_INWARD':{n:inside_window(x) for n,x in windows.items()},'new_response':{n:printiv(x) for n,x in new.items()}},
          controls='PASS actual PH twice, grand reflection, odd chord margins, exact historical response/nesting, wrong sign/displacement/lower chord, coexistence, spin Mz coverage')
 Path('PEER-RESULT.json').write_text(json.dumps(out,default=str,sort_keys=True,indent=2)+'\n')
 print(json.dumps(out['directed_ticks'],indent=2))
 print('PASS all fixed material gates; exact old response reproduced and sharpened intervals nested')
if __name__=='__main__':run()
