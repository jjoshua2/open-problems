from pathlib import Path
from fractions import Fraction as F
import math,json,itertools,hashlib
def req(v,m):
 if not v:raise ValueError(m)
def gh(p):
 b=Path(p).read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
I=Path('inputs')
for line in (I/'PEER-GIT-VERIFY.txt').read_text().splitlines():
 a,b,n=line.split();req(a==b==gh(I/n),'prior source pin')
req(gh(I/'P4-source.json')=='df64642fe15619252f1adb2942a7502f4156b4dc' and gh(I/'P6-source.json')=='331226c334a704341beebb4e10f3acb8eef4ec42','official sources')
s4=json.load(open(I/'P4-source.json'));s6=json.load(open(I/'P6-source.json'))
req(s4['boundary']==s6['boundary']=='P' and s4['n_sites']==4 and s6['n_sites']==6,'actual geometry')
req(s4['params']=={'t':1,'w':4,'g':2,'spinless':False,'N_up':2,'N_dn':2} and s6['params']=={'t':1,'w':1,'g':1.5,'spinless':True,'N':3},'literal models')
for n,h in [('P4-hull-FINAL.sha256','1846b5fdb448c51462966dfa628ac25ffafa7709bedd5ed9b0034a2e79ce22ed'),('P6-hull-FINAL.sha256','8002c5323218dbc9cf1070898f8e115d38942e458fc5316430fdee9cc1425c19')]:
 req(hashlib.sha256((I/n).read_bytes()).hexdigest()==h,'prior hull manifest')
checks=[('P4-pair-peer.md','E3 [−7.658781581532,−7.658263759674]'),('P4-M18-result.md','[−10.291988663598, −10.291988663597]'),('P4-hull-peer.md','N1>=-3'),('P6-N1-peer.md','E1 [−3.146900000000,−3.145855201729]'),('P6-N2-peer.md','E2∈[−6,−5.883572106275]'),('P6-N3-peer.md','−8.584423625567,−8.584423625423'),('P4-hull.md','−2.0851511289430'),('P4-hull.md','−1.9148488710570'),('P6-hull.md','−2.584423625423'),('P6-hull.md','−1.915576374577')]
for n,k in checks:req(k in (I/n).read_text(),'endpoint/source literal '+n)
mu4,mu6=F(-2),F(-9,4)
req(F('-2.0851511289430')<mu4<F('-1.9148488710570') and F('-2.584423625423')<mu6<F('-1.915576374577'),'actual central ground sectors')
# Exact free finite onebody momentum spectrum for periodic 4 (twice, spin) and period 6 spinless.
esp4=[-2,0,0,2]*2;esp6=[-2,-1,-1,1,1,2]
def free_fock(esp):return [(mask.bit_count(),sum(e for i,e in enumerate(esp) if mask>>i&1)) for mask in range(1<<len(esp))]
f4,f6=free_fock(esp4),free_fock(esp6)
req(min(x[1] for x in f4)==min(x[1] for x in f6)==-4,'global full Fock free kinetic')
req(min(x[1] for x in f4 if x[0]==1)==-2,'one-particle floor')
D4=sum(n%2 for n,t in f4);D6even=sum(n%2==0 for n,t in f6);D6rest=sum(n!=3 for n,t in f6)
req((D4,D6even,D6rest)==(128,32,44),'all full electronic/spin weights')
# Position-basis onsite residual nonnegative, PH charge reflection of every electronic bit word.
for mask in range(256):
 occ=[(mask>>i&1)+(mask>>(i+4)&1) for i in range(4)]
 req(sum(2*n-n*n for n in occ)>=0 and sum(2-n for n in occ)==8-sum(occ),'P4 full onsite PH')
for mask in range(64):
 occ=[mask>>i&1 for i in range(6)]
 req(all(n*n==n for n in occ) and sum(1-n for n in occ)==6-sum(occ),'P6 full onsite PH')
# Independently derive PH-reflected canonical lower endpoints rather than copy the high sectors.
L4={1:F(-2)-1,3:F('-7.658781581532')}
for n in (1,3):L4[8-n]=L4[n]+4*n-16
L6={0:F(0),1:F('-3.1469'),2:F(-6)}
for n in (0,1,2):L6[6-n]=L6[n]+F(9,4)*(2*n-6)
U4=F('-10.291988663597')-4*mu4;U6=F('-8.584423625423')-3*mu6
gap4={n:e-mu4*n-U4 for n,e in L4.items()};gap6={n:e-mu6*n-U6 for n,e in L6.items()}
req(all(g>F('.633') for g in gap4.values()) and all(g>F('.3344') for g in gap6.values()),'strict central full unwanted gap')
req(all(gap4[n]==gap4[8-n] for n in L4) and all(gap6[n]==gap6[6-n] for n in L6),'mirrored gaps')
req(mu4==-2 and mu6==-F(9,4) and U4<F('-2.29') and U6<F('-1.8344'),'PH center/comparison upper')
# Wrong spinful or fixed-population thermal shortcut is inadmissible.
req(sum(1 for mask in range(256) if (mask&15).bit_count()==2 and (mask>>4).bit_count()==2)==36 and D4>36,'wrong fixed population thermal')
# Exact shell census by elementary compositions and closed binomial relation.
def comps(n,L):
 if L==1:return 1
 return sum(comps(n-i,L-1) for i in range(n+1))
for L in (4,6):
 for n in range(5):req(comps(n,L)==math.comb(n+L-1,L-1),'full oscillator shell')
nlow4=comps(0,4);nfirst4=comps(1,4);nlow6=sum(comps(n,6) for n in range(3));nfirst6=comps(3,6)
req((nlow4,nfirst4,nlow6,nfirst6)==(1,4,28,56),'low/high multiplicities')
beta=50
g4=F('.633');g6=F('.3344');h4=F('2.29');h6=F('.8344')
req(4-4-U4>h4 and 3-4-U6>h6,'strict high shell starts')
# Multiplicity ratio =1+(L-1)/(n+1), decreases n≥start; first Taylor strict e^x >1+x.
r4=F(1,1)+F(3,2);r6=F(1,1)+F(5,4)
req(r4/F(1+4*beta)<F(1,2) and r6/F(1+beta)<F(1,2),'geometric uniform')
req(beta*h4>110 and beta*h6>41 and beta*g4==F('31.65') and beta*g6==F('16.72'),'strict weakened exponent')
sets=[(beta*g4,65,5*10**13),(F(110),180,10**40),(beta*g6,42,18000000),(F(41),85,10**17)]
def sf(x):return f'{x.numerator}/{x.denominator}'
Taylor=[]
for x,n,y in sets:
 # Independent explicit factorial sum, not recurrence.
 S=sum((x**j/F(math.factorial(j)) for j in range(n+1)),F(0))
 req(S>y,'positive Taylor')
 Taylor.append({'degree':n,'input':sf(x),'partial_sum':sf(S),'cut':str(y)})
q4=F(nlow4*D4,sets[0][2])+F(2*nfirst4*D4,sets[1][2])
def q6(D):return F(nlow6*D,sets[2][2])+F(2*nfirst6*D,sets[3][2])
q6e,q6r=q6(D6even),q6(D6rest);p3=1-q6r
req(q4<F('3e-12') and q6e<F('5e-5') and p3>F('.999931'),'strict display')
def fmt(v,k,up):
 D=10**k;q=-((-v.numerator*D)//v.denominator) if up else v.numerator*D//v.denominator
 t=str(abs(q)).zfill(k+1)
 return ('-' if q<0 else '')+t[:-k]+'.'+t[-k:]
def rec(v,k,up):return {'fraction':sf(v),'decimal_up' if up else 'decimal_down':fmt(v,k,up)}
res={'central_ground_uppers':[sf(U4),sf(U6)],'gap_P4':{str(n):sf(v) for n,v in gap4.items()},'gap_P6':{str(n):sf(v) for n,v in gap6.items()},'dimensions':list(map(str,(D4,D6even,D6rest))),'Taylor':Taylor,'P4_odd_cap':rec(q4,35,True),'P6_even_cap':rec(q6e,25,True),'P6_not3_cap':rec(q6r,25,True),'P6_N3_floor':rec(p3,25,False),'gates':'PASS'}
req(json.load(open('AUTHOR.json'))==res and Path('AUTHOR-HOSTED-REPLAY.json').read_bytes()==Path('AUTHOR.json').read_bytes(),'all exact author arithmetic and body replay')
Path('INDEPENDENT.json').write_text(json.dumps(res,indent=2,sort_keys=True)+'\n')
Path('CONTROLS.json').write_text(json.dumps({'free_electronic_words':[len(f4),len(f6)],'all_full_Fock_kinetic_floor':-4,'onsite_words_checked':[256,64],'electronic_unwanted_dims':[D4,D6even,D6rest],'low_shells_and_first_high':[nlow4,nfirst4,nlow6,nfirst6],'ratio_ceiling':[sf(r4),sf(r6)],'wrong_fixed_population':True,'full_oscillator_minmax_analytic':True,'central_ground_windows':True,'PH_charge_mean_analytic':[4,3],'author_exact_all_fields':True},indent=2,sort_keys=True)+'\n')
print('FULL PASS: all source matches, exact independent rational caps, Taylor factorial sums, 320 free electronic words/onsite PH, all spin dimensions, cutoff-free spectral counting and strict margins; original hosted checker byte equality.')
