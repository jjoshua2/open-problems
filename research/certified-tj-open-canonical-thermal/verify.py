from fractions import Fraction as F
from math import comb
from functools import lru_cache
import json,hashlib
rows=json.loads("[{\"id\":\"tJ/rectangular-4x8_32_O_h4_J0.4\",\"N\":32,\"X\":4,\"Y\":8,\"U\":\"-3764880526931353867109032303166988843369184622507063/202680055164653499600054124137861916105301391894988\",\"seed\":\"-110304322986606895055899579241031234806641688494/6000936788592515165629238516038353661749378125\"},{\"id\":\"tJ/rectangular-6x8_48_O_h6_J0.4\",\"N\":48,\"X\":6,\"Y\":8,\"U\":\"-34351069507245826608545771400577376955236282852628495973507915873646499699625052063284325004614/1243646059645772473586754698301038457066683994083170160083597813016279285753432932613671555265\",\"seed\":\"-1456077583620046901715695747698728893841797352580390534835299329299778168228368875835331163/53936562804710160765586463355948616005846246100027390432812702338274096549888784376256250\"},{\"id\":\"tJ/rectangular-8x10_80_O_h10_J0.4\",\"N\":80,\"X\":8,\"Y\":10,\"U\":\"-73793552118988445728903440937165130122039874072884013104705361881649791206754697487761887425315949340500769660062057366142182708355744022928/1569784054729238634634888306182496526658144178614471393124316090832590237958894149234282328982452008616749127053956464803636528221844721875\",\"seed\":\"-496436862025660921685718968216171403656523708157536054428795154285876008649003908916823769/10787312560912514451419233962847870562519351926143792468848142857531154405296137097645000\"},{\"id\":\"tJ/rectangular-8x12_96_O_h12_J0.4\",\"N\":96,\"X\":8,\"Y\":12,\"U\":\"-334537274534922978470290606071254109596190600544163563281435567467245172252232037025560966650924319/5824239916602753904965386746017250481119278542242295162380791805574160497516288963387321286956250\",\"seed\":\"-677261148541955048585294796802203737602287620993/12001873577185030331258477032076707323498756250\"},{\"id\":\"tJ/square_144_O_h18_J0.4\",\"N\":144,\"X\":12,\"Y\":12,\"U\":\"-100151302720243300354441431318815081108162133498097362052841663871523239410094234934438075915899633/1155776421907659999622183207916824034912569418221752262921475752298025058554598230360290605450000\",\"seed\":\"-204335784393289499428848238273959920308763733297/2400374715437006066251695406415341464699751250\"},{\"id\":\"tJ/square_64_O_h8_J0.4\",\"N\":64,\"X\":8,\"Y\":8,\"U\":\"-16822190704683449381749505086909532713896626021995967855386912959579904403459749365010491212398679/442124235586347744800756585720547240579942822340512414980091794118491256627291295113566511400000\",\"seed\":\"-44893355748444747924533031185278359941374973397/1200187357718503033125847703207670732349875625\"}]")
bounds=json.loads("[{\"id\":\"tJ/rectangular-4x8_32_O_h4_J0.4\",\"C\":\"-26\",\"geom\":4},{\"id\":\"tJ/rectangular-6x8_48_O_h6_J0.4\",\"C\":\"-199/5\",\"geom\":7},{\"id\":\"tJ/rectangular-8x10_80_O_h10_J0.4\",\"C\":\"-337/5\",\"geom\":13},{\"id\":\"tJ/rectangular-8x12_96_O_h12_J0.4\",\"C\":\"-406/5\",\"geom\":17},{\"id\":\"tJ/square_144_O_h18_J0.4\",\"C\":\"-123\",\"geom\":27},{\"id\":\"tJ/square_64_O_h8_J0.4\",\"C\":\"-268/5\",\"geom\":10}]")
K0=F(-168572841109,352000000000);J=F(2,5)
def ceil(x):return -(-x.numerator//x.denominator)
def up(x,scale=10**12):return F(ceil(x*scale),scale)
def dn(x,scale=10**12):return -up(-x,scale)
@lru_cache(None)
def logI(x):
 x=F(x);assert x>0
 k=x.numerator.bit_length()-x.denominator.bit_length();z=x/F(2)**k
 if z<1:k-=1;z*=2
 assert 1<=z<=2
 def s(t):
  s=sum((2*t**(2*i+1)/F(2*i+1) for i in range(36)),F(0))
  return s,s+2*t**73/(73*(1-t*t))
 a,b=s((z-1)/(z+1));c,d=s(F(1,3))
 return dn(a+k*(c if k>=0 else d),10**15),up(b+k*(d if k>=0 else c),10**15)
# rational downward exponent argument quantization; alternating Taylor even upper, repeated directed squaring
D=10**100
@lru_cache(None)
def expminus(x):
 assert x>=0
 if x>=512:return F(1,2**512)
 z=dn(x,10**8);k=0
 while z>1:z/=2;k+=1
 t=F(1);v=t
 for i in range(1,41):t=-t*z/i;v+=t
 assert 0<=v<=1
 y=ceil(v*D)
 for i in range(k):y=(y*y+D-1)//D
 return F(y,D)
def dim(N,h,j=0):
 n=N-h;return comb(N-2*j,h)*comb(n-2*j,n//2-j) if n>=2*j else 0
def matchingZ(N,h,m,r):
 return sum((comb(m,j)*(r-1)**j*dim(N,h,j) for j in range(min(m,(N-h)//2)+1)),F(0))
def moments(N,X,Y,h,U,K,T):
 # Four open horizontal/vertical parity matchings. Each bond exactly once.
 ms=[(X//2)*Y,((X-1)//2)*Y,(Y//2)*X,((Y-1)//2)*X]
 M=sum(ms);assert M==2*N-X-Y
 base=max(F(0),(K-U-T*logI(F(dim(N,h)))[1])/(J*M))
 best=base;rr=F(1)
 for r in map(F,['1/16','1/8','1/4','1/2','3/4','1','3/2','2','4']):
  l=logI(r)[0];z=sum((logI(matchingZ(N,h,m,r))[1] for m in ms),F(0))/4
  den=J-T*l/4
  if den>0:
   val=(K-U-T*z)/(M*den)
   # Numerical lower only divide positive numerator using upper denominator, lower log r
   if val>best:best=val;rr=r
 return dn(base),dn(best),str(rr)
def tail(N,h,U,K,T,S):
 n=N-h;v=F(0)
 for s in range(S,n//2+1):
  m=n//2-s
  d=comb(N,h)*(comb(n,m)-(comb(n,m-1)if m else 0))
  gap=K-4*J*m-U
  if gap<=0:return F(1)
  v+=d*expminus(gap/T)
  if v>=1:return F(1)
 return up(v)
# Independent direct diagonal trace of r^P on literal disjoint pairs, fixed species, across small charge sectors.
from itertools import product
for Ntest in (4,6,8):
 for ht in range(0,Ntest+1,2):
  for mt in range(Ntest//2+1):
   for rr in (F(1,4),F(1),F(3,2)):
    v=F(0)
    for cfg in product(range(3),repeat=Ntest):
     if cfg.count(0)!=ht or cfg.count(1)!=(Ntest-ht)//2:continue
     c=1
     for k in range(mt):
      if {cfg[2*k],cfg[2*k+1]}=={1,2}:c*=1+(rr-1)/2
     v+=c
    assert v==matchingZ(Ntest,ht,mt,rr)
print('literal small fixed-species diagonal trace control PASS')
out=[]
for a in rows:
 N,X,Y=a['N'],a['X'],a['Y'];h=N//8;n=N-h;M=2*N-X-Y;K=N*K0;U=F(a['U']);V=F(a['seed']);assert U<V
 bd=next(b for b in bounds if b['id']==a['id']);C=F(bd['C']);geom=bd['geom']
 assert C==-F(4,5)*4*h-J*(F(M,2)+F(n,4))  # H lower with W=4h−Dh
 lD=logI(F(dim(N,h)))[1]
 for T in map(F,['.01','.025','.05','.075','.1','.125','.15','.2','.25','.3','.4','.5']):
  ob,op,orr=moments(N,X,Y,h,V,K,T);nb,np,nrr=moments(N,X,Y,h,U,K,T)
  aold=min(F(geom),(V-C+T*lD)/F(9,5));anew=min(F(geom),(U-C+T*lD)/F(9,5))
  assert np>=op and np>=nb and anew<=aold
  # entropy via upper D; exact joint and adjacent-hole cap; W standalone if useful
  go=up(V-C+T*lD);gn=up(U-C+T*lD)
  tails=[]
  for S in range(1,n//2+1):
   p,q=tail(N,h,V,K,T,S),tail(N,h,U,K,T,S);assert q<=p
   tails.append([S,str(p),str(q)])
  out.append(dict(N=N,id=a['id'],T=str(T),D_lower_old=str(ob),D_lower_new=str(nb),singlet_old=str(op),singlet_new=str(np),r_old=orr,r_new=nrr,A_old=str(up(aold)),A_new=str(up(anew)),joint_old=str(go),joint_new=str(gn),spin=tails))
raw=json.dumps(out,separators=(',',':'),sort_keys=True).encode()
print('SHA',hashlib.sha256(raw).hexdigest(),len(raw))
material=F(1,1000)
print('singlet gains',sum(F(x['singlet_new'])-F(x['singlet_old'])>=material for x in out),'tilt gains',sum(F(x['singlet_new'])-F(x['D_lower_new'])>=material for x in out),'rescues',sum(F(x['singlet_old'])==0<F(x['singlet_new']) for x in out),'A gains',sum(F(x['A_old'])-F(x['A_new'])>=material for x in out))
print('tail material',sum(F(p)-F(q)>=material for x in out for s,p,q in x['spin']),'rescues',sum(F(p)==1>F(q) for x in out for s,p,q in x['spin']),'all',sum(len(x['spin']) for x in out))
for x in out:
 if F(x['T']) in [F('.05'),F('.1'),F('.125'),F('.2'),F('.3')]:
  v=[(s,float(F(p)),float(F(q))) for s,p,q in x['spin'] if F(p)-F(q)>=F(1,20)]
  print(x['N'],x['T'],float(F(x['singlet_old'])),float(F(x['singlet_new'])),float(F(x['D_lower_new'])),float(F(x['A_old'])),float(F(x['A_new'])),v)
print('ROWSARMOR',__import__('base64').b64encode(__import__('zlib').compress(raw,9)).decode())
