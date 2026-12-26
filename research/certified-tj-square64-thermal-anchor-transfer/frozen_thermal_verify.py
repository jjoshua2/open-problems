import json
ROWS=json.loads("[{\"h\":8,\"fams\":[[1,8]],\"P\":16,\"Q\":256,\"minA\":8,\"maxA\":8,\"maxI\":0,\"maxD\":16,\"maxQ\":1,\"Lint\":-528,\"B\":16,\"floor\":\"-132/5\",\"gap\":\"811441053562900050526353632135531758499609021/87605614307226010198493936354806853734615875\",\"anchor\":\"-3124229271273666719766593551902432697093468121/87605614307226010198493936354806853734615875\",\"cap\":\"122795898530343081836903482908234443776332549179998116461212998571601649357491740832250000/781232481937612310619475140811666973410654450691378718957516113700226535464678750696828441\",\"cap_outward_1e9\":\"157182275\",\"strict\":true},{\"h\":8,\"fams\":[[2,4]],\"P\":128,\"Q\":1536,\"minA\":10,\"maxA\":10,\"maxI\":0,\"maxD\":12,\"maxQ\":1,\"Lint\":-536,\"B\":12,\"floor\":\"-134/5\",\"gap\":\"776398807840009646446956057593609017005762671/87605614307226010198493936354806853734615875\",\"anchor\":\"-3124229271273666719766593551902432697093468121/87605614307226010198493936354806853734615875\",\"cap\":\"92096923897757311377677612181175832832249411884998587345909748928701237018118805624187500/694892032713145535823110762099318611720979073558524484432813605415145566953360828001241741\",\"cap_outward_1e9\":\"132534149\",\"strict\":true},{\"h\":8,\"fams\":[[3,3]],\"P\":576,\"Q\":6144,\"minA\":8,\"maxA\":10,\"maxI\":4,\"maxD\":12,\"maxQ\":1,\"Lint\":-608,\"B\":12,\"floor\":\"-152/5\",\"gap\":\"461018596333996009732377886716304343561145521/87605614307226010198493936354806853734615875\",\"anchor\":\"-3124229271273666719766593551902432697093468121/87605614307226010198493936354806853734615875\",\"cap\":\"92096923897757311377677612181175832832249411884998587345909748928701237018118805624187500/304635070063525270442077324849121854409348209279830440563311976349962045827598507362548941\",\"cap_outward_1e9\":\"302318850\",\"strict\":true},{\"h\":8,\"fams\":[[2,5]],\"P\":5632,\"Q\":62464,\"minA\":7,\"maxA\":10,\"maxI\":6,\"maxD\":12,\"maxQ\":2,\"Lint\":-644,\"B\":13,\"floor\":\"-161/5\",\"gap\":\"303328490580989191375088801277652006838836946/87605614307226010198493936354806853734615875\",\"anchor\":\"-3124229271273666719766593551902432697093468121/87605614307226010198493936354806853734615875\",\"cap\":\"99771667555903753992484079862940485568270196208748469624735561339426340102962039426203125/191779840754045002582285939772540553083675585091082156657573870860343390334236813400810041\",\"cap_outward_1e9\":\"520240643\",\"strict\":true},{\"h\":8,\"fams\":[[1,8],[2,4],[3,3],[2,5]],\"P\":6224,\"Q\":68864,\"minA\":7,\"maxA\":10,\"maxI\":6,\"maxD\":16,\"maxQ\":2,\"Lint\":-644,\"B\":16,\"floor\":\"-161/5\",\"gap\":\"303328490580989191375088801277652006838836946/87605614307226010198493936354806853734615875\",\"anchor\":\"-3124229271273666719766593551902432697093468121/87605614307226010198493936354806853734615875\",\"cap\":\"30698974632585770459225870727058610944083137294999529115303249642900412339372935208062500/53701017932121082606676335704458627822934484515582950873512827023129674897191628701714229\",\"cap_outward_1e9\":\"571664669\",\"strict\":true},{\"h\":8,\"fams\":[[2,4,7]],\"P\":56960,\"Q\":569088,\"minA\":7,\"maxA\":10,\"maxI\":12,\"maxD\":11,\"maxQ\":2,\"Lint\":-776,\"B\":22,\"floor\":\"-194/5\",\"gap\":\"-274868563846702475934971178664073227809627829/87605614307226010198493936354806853734615875\",\"anchor\":\"-3124229271273666719766593551902432697093468121/87605614307226010198493936354806853734615875\",\"cap\":\"1\",\"strict\":false},{\"h\":14,\"fams\":[[2,7]],\"P\":128,\"Q\":2048,\"minA\":19,\"maxA\":19,\"maxI\":0,\"maxD\":18,\"maxQ\":2,\"Lint\":-232,\"B\":22,\"floor\":\"-58/5\",\"gap\":\"2289773549310568826982607282056020740926203194699605379054474013913321874102498509339500430311511371561419727306650040110371975617561669661841/91116052318689837489031428917964961787416639663470769790295058870290940148433468419619155241263571601682073035654415696238648995791799798165\",\"anchor\":\"-669343951241474188371074371500882859532047242959173261724379339361739355964865348601416526222033760428186354904048252437348060793749309464111/18223210463737967497806285783592992357483327932694153958059011774058188029686693683923831048252714320336414607130883139247729799158359959633\",\"cap\":\"182646969783128921633364708117914127995656977605370094750406278408603081757711204398284668350543979537574386319250266517850542883797997035701264055089272430922542929301391411645134215822333507567758801618060580107820056898305097892959950954126525088721110415977156391930964222078950/5425709876905448893067280979424584042511956176281999347732508154075146736484182869252563451653524908890442085175500361343211629054929650005126733202117405333198141675451959963956645067493458918659292230746607509224921840315084006988352001596634010167007068828339603862757547513588231\",\"cap_outward_1e9\":\"33663240\",\"strict\":true},{\"h\":14,\"fams\":[[2,8]],\"P\":1920,\"Q\":26880,\"minA\":18,\"maxA\":19,\"maxI\":6,\"maxD\":14,\"maxQ\":1,\"Lint\":-350,\"B\":14,\"floor\":\"-35/2\",\"gap\":\"700875536252119514318928740576010986552178008274051134916693266631442130890696418265498965755222519644598198558515595001025578616956020341067/36446420927475934995612571567185984714966655865388307916118023548116376059373387367847662096505428640672829214261766278495459598316719919266\",\"anchor\":\"-669343951241474188371074371500882859532047242959173261724379339361739355964865348601416526222033760428186354904048252437348060793749309464111/18223210463737967497806285783592992357483327932694153958059011774058188029686693683923831048252714320336414607130883139247729799158359959633\",\"cap\":\"18596782377918581111760770281096711214103255901637682374586821074330495597148777175098075322964477916553028425232754409090237093623068789089583249245453192966658916437959852822050029247364866225080896164747986338250769429645609967283195006238337099942513060535855923542061811702584/509823299694614676644002731775542523348423844476405557368236549660745405820437245307460050106143004867020434302342141915762296625831114545739000554093069799059931764734592082587834460348803752298347558000737476861377497703702305812995187696494922377776816283968514462619924818401073\",\"cap_outward_1e9\":\"36476918\",\"strict\":true},{\"h\":14,\"fams\":[[3,5]],\"P\":1920,\"Q\":28672,\"minA\":18,\"maxA\":20,\"maxI\":4,\"maxD\":16,\"maxQ\":1,\"Lint\":-310,\"B\":16,\"floor\":\"-31/2\",\"gap\":\"773768378107071384310153883710382955982111320004827750748929313727674883009443193001194289948233376925943856987039127558016497813589460179599/36446420927475934995612571567185984714966655865388307916118023548116376059373387367847662096505428640672829214261766278495459598316719919266\",\"anchor\":\"-669343951241474188371074371500882859532047242959173261724379339361739355964865348601416526222033760428186354904048252437348060793749309464111/18223210463737967497806285783592992357483327932694153958059011774058188029686693683923831048252714320336414607130883139247729799158359959633\",\"cap\":\"21253465574764092699155166035539098530403721030443065570956366942091994968170031057254943226245117618917746771694576467531699535569221473245237999137660791961895904500525546082342890568416989971521024188283412958000879348166411391180794292843813828505729212040978198333784927660096/619970968533211879446384286431599049008538015336257337788082348515502167655644083030331448625713360491515776839938663934548399359500159462860028138279187985116396347179408771659784249014681806891765656842511186489732537269696364602183924481455857605516862367500382935640670263460897\",\"cap_outward_1e9\":\"34281389\",\"strict\":true},{\"h\":14,\"fams\":[[4,4]],\"P\":7680,\"Q\":107520,\"minA\":16,\"maxA\":20,\"maxI\":8,\"maxD\":16,\"maxQ\":1,\"Lint\":-386,\"B\":16,\"floor\":\"-193/10\",\"gap\":\"3176359892913314156634130558775381070326190138581760903338404121224163269919121605016865869907563740456935529864222078498668756699929622431941/182232104637379674978062857835929923574833279326941539580590117740581880296866936839238310482527143203364146071308831392477297991583599596330\",\"anchor\":\"-669343951241474188371074371500882859532047242959173261724379339361739355964865348601416526222033760428186354904048252437348060793749309464111/18223210463737967497806285783592992357483327932694153958059011774058188029686693683923831048252714320336414607130883139247729799158359959633\",\"cap\":\"531336639369102317478879150888477463260093025761076639273909173552299874204250776431373580656127940472943669292364411688292488389230536831130949978441519799047397612513138652058572264210424749288025604707085323950021983704160284779519857321095345712643230301024454958344623191502400/10620598808677382894169937949968128769425989129694589839876532867698887420564604050248758217099567200538873190542054136244084608917062660000953974943802696456594360425677663764195941819437770037383318753208740195323213671520957911946513819869280421719177118369927083469830522368529881\",\"cap_outward_1e9\":\"50028878\",\"strict\":true},{\"h\":14,\"fams\":[[2,8],[3,5],[4,4]],\"P\":11520,\"Q\":163072,\"minA\":16,\"maxA\":20,\"maxI\":8,\"maxD\":16,\"maxQ\":1,\"Lint\":-386,\"B\":16,\"floor\":\"-193/10\",\"gap\":\"3176359892913314156634130558775381070326190138581760903338404121224163269919121605016865869907563740456935529864222078498668756699929622431941/182232104637379674978062857835929923574833279326941539580590117740581880296866936839238310482527143203364146071308831392477297991583599596330\",\"anchor\":\"-669343951241474188371074371500882859532047242959173261724379339361739355964865348601416526222033760428186354904048252437348060793749309464111/18223210463737967497806285783592992357483327932694153958059011774058188029686693683923831048252714320336414607130883139247729799158359959633\",\"cap\":\"531336639369102317478879150888477463260093025761076639273909173552299874204250776431373580656127940472943669292364411688292488389230536831130949978441519799047397612513138652058572264210424749288025604707085323950021983704160284779519857321095345712643230301024454958344623191502400/10620598808677382894169937949968128769425989129694589839876532867698887420564604050248758217099567200538873190542054136244084608917062660000953974943802696456594360425677663764195941819437770037383318753208740195323213671520957911946513819869280421719177118369927083469830522368529881\",\"cap_outward_1e9\":\"50028878\",\"strict\":true},{\"h\":14,\"fams\":[[2,7,13]],\"P\":87936,\"Q\":1229696,\"minA\":16,\"maxA\":19,\"maxI\":18,\"maxD\":17,\"maxQ\":5,\"Lint\":-592,\"B\":40,\"floor\":\"-148/5\",\"gap\":\"649684607574151752180041561532651428752703680757131522829162954248084951430696077786355635968767082731142412664870557578076293693309273294871/91116052318689837489031428917964961787416639663470769790295058870290940148433468419619155241263571601682073035654415696238648995791799798165\",\"anchor\":\"-669343951241474188371074371500882859532047242959173261724379339361739355964865348601416526222033760428186354904048252437348060793749309464111/18223210463737967497806285783592992357483327932694153958059011774058188029686693683923831048252714320336414607130883139247729799158359959633\",\"cap\":\"332085399605688948424299469305298414537558141100672899546193233470187421377656735269608487910079962795589793307727757305182805243269085519456843736525949874404623507820711657536607665131515468305016002941928327468763739815100177987199910825684591070402018938140284348965389494689000/754175488924468508700853094132724196857925933067425308033208910123239147377242662228550244434959434244336218718166403817282426352650975951375844342302367291039230813828087711752498637991474347299547624400287365711576430479228017057733148132473676619774743555735907417091754009595641\",\"cap_outward_1e9\":\"440329081\",\"strict\":true}]")
MOMS=json.loads("[{\"h\":8,\"fams\":[[1,8]],\"count\":16,\"sumA\":128,\"sumE\":1664,\"sumAdjacent\":4608,\"sumDisjoint\":81088},{\"h\":8,\"fams\":[[2,4]],\"count\":128,\"sumA\":1280,\"sumE\":13568,\"sumAdjacent\":38400,\"sumDisjoint\":673920},{\"h\":8,\"fams\":[[3,3]],\"count\":576,\"sumA\":5376,\"sumE\":60672,\"sumAdjacent\":171904,\"sumDisjoint\":2993280},{\"h\":8,\"fams\":[[2,5]],\"count\":5632,\"sumA\":45312,\"sumE\":585984,\"sumAdjacent\":1643264,\"sumDisjoint\":28549504},{\"h\":8,\"fams\":[[1,8],[2,4],[3,3],[2,5]],\"count\":6224,\"sumA\":50816,\"sumE\":648320,\"sumAdjacent\":1819776,\"sumDisjoint\":31623872},{\"h\":8,\"fams\":[[2,4,7]],\"count\":56960,\"sumA\":437504,\"sumE\":5905664,\"sumAdjacent\":16444928,\"sumDisjoint\":286765696},{\"h\":14,\"fams\":[[2,7]],\"count\":128,\"sumA\":2432,\"sumE\":11648,\"sumAdjacent\":31744,\"sumDisjoint\":492416},{\"h\":14,\"fams\":[[2,8]],\"count\":1920,\"sumA\":34944,\"sumE\":173184,\"sumAdjacent\":473088,\"sumDisjoint\":7251072},{\"h\":14,\"fams\":[[3,5]],\"count\":1920,\"sumA\":36608,\"sumE\":174848,\"sumAdjacent\":478976,\"sumDisjoint\":7395456},{\"h\":14,\"fams\":[[4,4]],\"count\":7680,\"sumA\":139776,\"sumE\":692736,\"sumAdjacent\":1895680,\"sumDisjoint\":29004032},{\"h\":14,\"fams\":[[2,8],[3,5],[4,4]],\"count\":11520,\"sumA\":211328,\"sumE\":1040768,\"sumAdjacent\":2847744,\"sumDisjoint\":43650560},{\"h\":14,\"fams\":[[2,7,13]],\"count\":87936,\"sumA\":1459072,\"sumE\":7790464,\"sumAdjacent\":20809728,\"sumDisjoint\":320403072}]")
#!/usr/bin/env python3
"""All certificate decisions use directed fixed-point integer arithmetic.
Analytic GT/Fischer and variational arguments in README. TDL midpoint error explicit."""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations
D=1<<90
def check(c):
 if not c: raise RuntimeError("failed enclosure")
def ceildiv(x,d):return -((-x)//d)
class I:
 __slots__=('l','u')
 def __init__(self,x=0):
  if isinstance(x,I):self.l=x.l;self.u=x.u;return
  z=F(x)*D;self.l=z.numerator//z.denominator;self.u=ceildiv(z.numerator,z.denominator)
 @classmethod
 def raw(cls,l,u):
  a=object.__new__(cls);a.l=l;a.u=u;return a
 def __add__(a,b):
  b=I(b);return I.raw(a.l+b.l,a.u+b.u)
 __radd__=__add__
 def __neg__(a):return I.raw(-a.u,-a.l)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b);z=(a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u);return I.raw(min(z)//D,ceildiv(max(z),D))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b);check(b.l>0 or b.u<0)
  if b.u<0:return (-a)/(-b)
  z=(a.l*D//b.l,a.l*D//b.u,a.u*D//b.l,a.u*D//b.u)
  w=(ceildiv(a.l*D,b.l),ceildiv(a.l*D,b.u),ceildiv(a.u*D,b.l),ceildiv(a.u*D,b.u))
  return I.raw(min(z),max(w))
 def __rtruediv__(a,b):return I(b)/a
 def __pow__(a,n):
  check(isinstance(n,int) and n>=0);b=I(1)
  while n:
   if n&1:b=b*a
   a=a*a;n//=2
  return b
 def sqrt(a):
  check(a.l>=0);l=isqrt(a.l*D);u=isqrt(a.u*D)
  return I.raw(l,u+(u*u<a.u*D))
 def lower(a):return F(a.l,D)
 def upper(a):return F(a.u,D)
def expand(a,r):
 r=I(r);return I.raw(a.l-r.u,a.u+r.u)
def exp_pos(x):
 # point or nonnegative interval, norm down to <=1/4.
 check(x.l>=0)
 m=0
 while x.u>D//4:x=x/2;m+=1
 s=I(1);v=I(1)
 for k in range(1,27):v=v*x/k;s=s+v
 rem=v*x/27/(1-x/28)
 s=I.raw(s.l,s.u+rem.u)
 for _ in range(m):s=s*s
 return s
def exp(a):
 a=I(a)
 if a.l>=0:return exp_pos(a)
 if a.u<=0:return 1/exp_pos(-a)
 return I.raw((1/exp_pos(I.raw(-a.l,-a.l))).l,exp_pos(I.raw(a.u,a.u)).u)
def log1_2(a):
 # [1,2] (endpoints may have interval rounding +/-1 ulp)
 u=(a-1)/(a+1);u2=u*u
 s=u;v=u
 for k in range(1,35):v=v*u2;s+=v/(2*k+1)
 # |u|<=1/3 plus tiny rounding, remainder geometric
 rem=2*v*u2/71/(1-u2)
 return expand(2*s,max(abs(rem.l),abs(rem.u))/F(D))
LN2=log1_2(I(2))
def logpt(x):
 check(x>0);k=x.bit_length()-D.bit_length()
 a=I.raw(x,x)
 if k>=0:a=a/(1<<k)
 else:a=a*(1<<(-k))
 check(a.l>=D-2 and a.u<=2*D+2)
 return log1_2(a)+k*LN2
def log(a):
 a=I(a);check(a.l>0)
 return I.raw(logpt(a.l).l,logpt(a.u).u)
def atan(x,N=45):
 a=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(N))
 b=a+(-1)**N*x**(2*N+1)/(2*N+1)
 return I.raw(I(min(a,b)).l,I(max(a,b)).u)
PI=16*atan(F(1,5))-4*atan(F(1,239))
def cos(a):
 v=I(1);s=v;z=a*a
 for j in range(1,33):v=-v*z/((2*j-1)*(2*j));s+=v
 # Lagrange/Taylor even degree 64; next nonzero term 66, bound by alternating
 rem=v*z/(65*66)
 return expand(s,F(max(abs(rem.l),abs(rem.u)),D))

from itertools import product,combinations
from math import comb,floor,ceil
from functools import lru_cache
from collections import Counter
import json,zlib,base64,hashlib
U={r['h']:F(r['anchor']) for r in ROWS}
LO={8:F(-141757,3125),14:F(-15131291,300000)}
J={8:F(2,5),14:F(1,5)}
def fall(n,k):
 a=1
 for i in range(k):a*=n-i
 return a
# Spin conditional trace moments, exact at fixed mask or mask ensemble; E occupied edges, C their sharing pairs, D disjoint.
def moments(h,E,C,D,A):
 n=64-h;p=n//2;j=J[h]
 S1=E*F(p*p,fall(n,2))
 S2=S1+2*(C*F(p*p*(p-1),2*fall(n,3))+D*F(p*p*(p-1)**2,fall(n,4)))
 return -j*S1,4*h-2*A+j*j*S2
G={}
for h in (8,14):
 n=64-h;p=n//2
 E=128*F(fall(n,2),fall(64,2));C=384*F(fall(n,3),fall(64,3));Dpairs=(comb(128,2)-384)*F(fall(n,4),fall(64,4));A=128*F(fall(h,2),fall(64,2))
 mu,H2=moments(h,E,C,Dpairs,A);var=H2-mu*mu
 check(mu==-J[h]*F(n*n,126) and var>0 and mu>LO[h]);G[h]=(mu,var,comb(64,h)*comb(n,p),comb(n,p),mu-LO[h])
def bend(T,M):
 # exact Bennett coefficient for X>=-M, integral remainder; positive.
 x=I(M/T);r=(exp(x)-1-x)/(M*M)
 return I.raw(max(0,r.l),r.u)
@lru_cache(None)
def Z_dimer(h,T):
 # projected local dimer rank polynomial p(x,y)=1+2coshβ(x+y)+x²+y²+(1+e^{βJ})xy.
 # For T<.05 no use (pure anchor and uniform Jensen always available).
 p=(64-h)//2;beta=1/T;w=exp(beta)+exp(-beta);d=1+exp(J[h]*beta)
 vals=[(0,0,I(1)),(1,0,w),(0,1,w),(2,0,I(1)),(0,2,I(1)),(1,1,d)]
 X={(0,0):I(1)}
 for k in range(32):
  Y={}
  for (a,b),z in X.items():
   for i,j,t in vals:
    if a+i<=p and b+j<=p and a+b+i+j+2*(31-k)>=2*p:
     key=(a+i,b+j);Y[key]=Y.get(key,I(0))+z*t
  X=Y
 check((p,p) in X and X[p,p].l>0)
 return log(X[p,p]).lower()
@lru_cache(None)
def partition_lower(h,T):
 mu,var,dim,sp,M=G[h]
 v={'pure_anchor':(mu-U[h])/T,'uniform_Jensen':log(I(dim)).lower()}
 if T>=F(1,20):v['canonical_dimer_Peierls']=Z_dimer(h,T)+mu/T
 return max(v.values()),max(v,key=v.get)
PGRID=10**12
def rnddn(x,p=PGRID):return F(floor(x*p),p)
def rndup(x,p=PGRID):return F(ceil(x*p),p)
def exp_down(x):
 if x<-60:return F(0)
 return exp(x).lower()
def exp_unit_upper(x):
 if x>=0:return F(1)
 if x<-60:return F(1,2**60)
 return min(F(1),exp(x).upper())
def spectral_cut(L,B,h,T,rank,denom):
 mu,var,dim,sp,M=G[h]
 lr=log(I(rank)).upper();ln2=LN2.upper()
 best=(F(1),None,None)
 for k in range(1,101):
  Ec=mu+T*(lr-denom+k*ln2)
  if Ec>=L:continue
  f=F(B)/(B+(L-Ec)**2)
  value=f+(1-f)*F(1,2**k)
  if value<best[0]:best=(value,k,Ec)
 return best
TS=list(map(F,['.001','.005','.01','.025','.05','.075','.1','.2','.3','.5','1','2','4','8','16','32','48','64','128','256','1024','4096']))
out=[];thresholds=[];compare=[]
for idx,(r,m)in enumerate(zip(ROWS,MOMS)):
 h=r['h'];fam=r['fams'];check(h==m['h'] and fam==m['fams'] and r['P']==m['count'])
 mu,var,dim,sp,M=G[h];c=m['count'];rank=c*sp;ratio0=F(rank,dim)
 a,e,C,Dpairs=[F(m[k],c)for k in ('sumA','sumE','sumAdjacent','sumDisjoint')]
 mm,h2=moments(h,e,C,Dpairs,a)
 delta=mu-mm;vP=h2-2*mu*mm+mu*mu
 check(delta>0 and vP>0)
 # high-T uniformly enhanced vs exact infinite-T class: beta^{-1} bend increases in beta.
 # Since exp(beta delta)>1+beta delta, sufficient strictly beta delta > var*bend.
 for T0 in range(1,513):
  if F(delta,T0)>var*bend(F(T0),M).upper():break
 else:raise RuntimeError('no proven highT threshold')
 thresh=dict(idx=idx,h=h,fams=fam,rank=str(rank),dim=str(dim),p0=str(ratio0),mu=str(mu),variance=str(var),event_mean=str(mm),event_centered_second=str(vP),delta=str(delta),T_sufficient=T0,margin=str(F(delta,T0)-var*bend(F(T0),M).upper()))
 thresholds.append(thresh);local=[]
 for T in TS:
  L=F(r['floor']);B=r['B'];kappa=bend(T,M);z,src=partition_lower(h,T)
  # centered partition Jensen lower and upper, trace-class moment exact.
  lnZhi=(log(I(dim))+log(1+var*kappa)).upper()
  # ratio lower to p0 directly avoiding rounding tiny absolute probabilities before comparison.
  lnRelLow=(I(delta/T)-log(1+var*kappa)).lower()
  relL=max(F(0),rnddn(exp_down(lnRelLow)))
  # upper numerator via both min spectral and conditional Bennett expansions
  lnN=(log(I(rank))+min(I(M/T).upper(),log(1+I(delta/T)+vP*kappa).upper())).upper()
  pglobal=exp_unit_upper(lnN-z)
  # baseline same denom but use full dimension, not rank; same coefficient 1-f.
  whole=spectral_cut(L,B,h,T,dim,z)
  pure=spectral_cut(L,B,h,T,rank,(mu-U[h])/T)
  rankcut=spectral_cut(L,B,h,T,rank,z)
  # Naive full dimension baseline also includes direct same global Bennett cap.
  upper=min(pglobal,rankcut[0])
  upper0=min(pglobal,whole[0])
  # ratio upper exact from absolute upper before rounding, retain high-T strength.
  relU=rndup(upper/ratio0);absU=min(F(1),rndup(upper))
  check(ratio0*relL <= upper and upper<=1 and relL<=relU)
  row=dict(idx=idx,h=h,fams=fam,T=str(T),p0=str(ratio0),rel_L=str(relL),rel_U=str(relU),p_L=str(ratio0*relL),p_U=str(absU),upper_exact=str(upper),global_cap=str(rndup(pglobal)),full_cut_cap=str(rndup(whole[0])),rank_pure_cap=str(rndup(pure[0])),rank_cut_cap=str(rndup(rankcut[0])),same_den_full_baseline=str(rndup(upper0)),strict_rank_over_full=rndup(upper)<rndup(upper0),denom_source=src,rank_cut_k=rankcut[1],rank_cut_E=str(rankcut[2])if rankcut[2]is not None else None,above_uniform=relL>1)
  out.append(row);local.append(row)
 for cold,hot in combinations(local,2):
  a,b=F(cold['rel_L']),F(cold['rel_U']);c,d=F(hot['rel_L']),F(hot['rel_U'])
  status='decrease'if a>d else 'increase'if c>b else 'overlap'
  compare.append(dict(idx=idx,h=h,fams=fam,cold=cold['T'],hot=hot['T'],status=status,strict_gap_rel=str(a-d if a>d else c-b if c>b else 0)))
raw=json.dumps(dict(global_moments={str(h):[str(x)for x in v]for h,v in G.items()},thresholds=thresholds,thermal=out,named_comparisons=compare),sort_keys=True,separators=(',',':')).encode()
print("RESULT_SHA256",hashlib.sha256(raw).hexdigest(),len(raw))
print("ARMOR",base64.b64encode(zlib.compress(raw,9)).decode())
print("SUMMARY",json.dumps(dict(rows=len(out),strict_cap=sum(F(x['p_U'])<1 for x in out),rank_gains=sum(x['strict_rank_over_full'] for x in out),above_uniform=sum(x['above_uniform']for x in out),comparisons=dict(Counter(x['status']for x in compare)),thresholds=[dict(idx=q['idx'],threshold=q['T_sufficient'],delta=q['delta'])for q in thresholds],examples=[{k:v for k,v in x.items()if k in ('idx','h','fams','T','p0','rel_L','rel_U','p_U','same_den_full_baseline','denom_source')}for x in out if x['T'] in ['1/100','1/10','1/2','1','4','64','4096']]),sort_keys=True))
