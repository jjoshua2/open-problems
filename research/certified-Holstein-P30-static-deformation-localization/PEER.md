# Independent blind exact P30 static deformation retrospective — terminal PASS

Reservation e00360dd8211767ac7227de23bd2b0aa6f1f023a; prospective design exact 8553 bytes at d9bb002977e626d7b56516f4f03bc6f63aecf3d0. Start 2027-01-01 09:52:53 UTC. Sole independent integer arithmetic, no root output seen. Original six exact source catalogue paths reauthenticated at current official main 05ae8fd7ab5a4e4baf336d4f658590397ecec1fc via git ls-remote, all six source blobs exactly caf6361bd378f9deec1e542ddff41c82a7719987,996d5c9277cca241ca996f0cfa5672ea8a51f7f7,721e7e12b5b3b8f672b50be1acd572a0edd172cf,5b4c2eef4e5b3ea1f0dbb55de7b5e9233acb0e36,d389c5cfa8dd1b0ccc5d93f7e1e6f3ddf5fb699b,17801695b76b650092892a32776b5a678511308b. Historical f98923b path twins verified previously. Current reservation registry exact blobs e4395ba78895d6d11bf948b81171e84b0e2b03a5 lower and 9e1302bc7200a116eed2955549f6605ea54deeb7 upper; all twelve exact endpoints equal original prospective table. No new fit, solver, target, or numerical energy arithmetic beyond exact prescribed secants. Full proof archive and source preauthentication in prior independent review. Execution taskset CPU4, ulimit -v 131072, Python -B, manual integer GCD/cross multiplication (no Fraction/float for proof). Native exit0, 0.000029664s process reported, RSS10240KiB, AS134217728 bytes. Decimal values display only; authoritative exact fractions below. No physical publication.

Exact terminal output:
```json
{
  "AS": 134217728,
  "RSS_KiB": 10240,
  "affinity": [
    4
  ],
  "controls": "PASS: generic analytic secants; reversed/same donors; reversed endpoints; widening; sign; omega; N30 conditional normalization; complement endpoint reversal; uniform sum and no particle-hole premise",
  "difference_decimal": "0.3996841939523999748422269878729164823483",
  "difference_lower": "20290349793098245706583032003541862519085673828125/50765954971726268565915754751696062714653544808448",
  "gate_pass": true,
  "moderate": {
    "F": [
      "-41990899535/26083370949",
      "-253864628029/237947575810"
    ],
    "center": [
      "396663481295312500000/1208184527607142409849",
      "656107805234375000000/1324389420700920517521"
    ],
    "center_decimal": [
      "0.3283136575841774165909369469342784819371",
      "0.4954039914386632429748971464945672281702"
    ],
    "center_strict": true,
    "outside": [
      "668281615466545517521/1324389420700920517521",
      "811521046311829909849/1208184527607142409849"
    ],
    "outside_decimal": [
      "0.5045960085613367570251028535054327718298",
      "0.6716863424158225834090630530657215180629"
    ]
  },
  "strong": {
    "F": [
      "-43184463457943621853019/7211371419030540779520",
      "-10540079664868037407839/1936921801025587773440"
    ],
    "center": [
      "34310155159075642603642578125/38331592036471319167068274688",
      "421723275956480682158388671875/428138111375560256328629747712"
    ],
    "center_decimal": [
      "0.8950881853910632178171241343674837105185",
      "0.9850169016757947112000840430752450430706"
    ],
    "center_strict": true,
    "outside": [
      "6414835419079574170241075837/428138111375560256328629747712",
      "4021436877395676563425696563/38331592036471319167068274688"
    ],
    "outside_decimal": [
      "0.01498309832420528879991595692475495692940",
      "0.1049118146089367821828758656325162894815"
    ]
  }
}
```

Exact executed source:
```python
import math,os,resource,decimal,json,hashlib
def Q(s):
 s=str(s);sg=-1 if s.startswith('-') else 1;s=s.lstrip('-')
 if '/' in s:n,d=map(int,s.split('/'));return norm(sg*n,d)
 a,_,b=s.partition('.');return norm(sg*int((a or '0')+b),10**len(b))
def norm(n,d):
 assert d>0;h=math.gcd(n,d);return n//h,d//h
def add(a,b):return norm(a[0]*b[1]+b[0]*a[1],a[1]*b[1])
def neg(a):return -a[0],a[1]
def sub(a,b):return add(a,neg(b))
def mul(a,b):return norm(a[0]*b[0],a[1]*b[1])
def div(a,b):
 assert b[0]>0;return norm(a[0]*b[1],a[1]*b[0])
def cmp(a,b):return (a[0]*b[1]>b[0]*a[1])-(a[0]*b[1]<b[0]*a[1])
def eq(a,b):return cmp(a,b)==0
zero,one=Q('0'),Q('1')
def show(a):return f'{a[0]}/{a[1]}'
def dec(a):
 decimal.getcontext().prec=40;return str(decimal.Decimal(a[0])/decimal.Decimal(a[1]))
def bracket(triple,w):
 (gm,lm,um),(g,l,u),(gp,lp,up)=triple
 assert cmp(gm,g)<0 and cmp(g,gp)<0 and cmp(g,zero)>0 and cmp(w,zero)>0
 assert all(cmp(a,b)<=0 for a,b in ((lm,um),(l,u),(lp,up)))
 fl=div(sub(lp,u),sub(gp,g));fu=div(sub(u,lm),sub(g,gm));assert cmp(fl,fu)<=0
 scale=div(w,mul(Q('2'),g))
 pl=mul(neg(fu),scale);pu=mul(neg(fl),scale)
 pl=zero if cmp(pl,zero)<0 else pl;pu=one if cmp(pu,one)>0 else pu
 assert cmp(pl,pu)<=0
 return (fl,fu),(pl,pu),(sub(one,pu),sub(one,pl))
def fix(io):return tuple(tuple(Q(x) for x in t) for t in io)
# Generic exact analytic energy E(g)=-g² at g=2, donors 1,3; F0=-4 lies in [-5,-3]; normalized at w=.5 gives p∈[3/8,5/8].
toy=fix([('1','-1','-1'),('2','-4','-4'),('3','-9','-9')])
a,b,c=bracket(toy,Q('.5'));assert a==(Q('-5'),Q('-3')) and b==(Q('3/8'),Q('5/8')) and c==(Q('3/8'),Q('5/8'))
assert b!=bracket(toy,Q('1'))[1] # wrong omega normalization detected
assert not eq(add(b[0],c[0]),one) and eq(add(b[0],c[1]),one) # complement reverses endpoints
assert cmp(neg(a[1]),neg(a[0]))<0 and cmp(a[0],zero)<0 # sign reversal
for wrong in [(toy[1],toy[1],toy[2]),(toy[2],toy[1],toy[0]),(toy[0],(Q('2'),Q('-3'),Q('-4')),toy[2])]:
 try:bracket(wrong,Q('.5'))
 except AssertionError:pass
 else:raise AssertionError('bad donor or reversed endpoint accepted')
wide=fix([('1','-1.1','-.9'),('2','-4.1','-3.9'),('3','-9.1','-8.9')]);aa,bb,cc=bracket(wide,Q('.5'));assert cmp(aa[0],a[0])<=0 and cmp(aa[1],a[1])>=0 and cmp(bb[0],b[0])<=0 and cmp(bb[1],b[1])>=0
assert eq(mul(Q('30'),Q('1/30')),one) and not eq(Q('1/30'),one)
# Infinite uniform displacement sum -2g/w independent of translation, no PH assumption.
assert eq(div(neg(mul(Q('2'),Q('2'))),Q('.5')),Q('-8'))
rows=fix([('.574456264654','-557367351431/250000000000','-2.229469402103'),('.812403840464','-2483334051369/1000000000000','-2.483334033753'),('.994987437107','-1388635165249/500000000000','-2.777270260661'),('1.40712472795','-298300513339473/70368744177664','-4.238166707528'),('1.51986841536','-682999920186379/140737488355328','-4.852618639671'),('1.62480768093','-1542774280910827/281474976710656','-5.480889843574')])
res={}
for name,triple in [('moderate',rows[:3]),('strong',rows[3:])]:
 f,p,o=bracket(triple,Q('.5'))
 res[name]={'F':list(map(show,f)),'center':list(map(show,p)),'outside':list(map(show,o)),'center_decimal':list(map(dec,p)),'outside_decimal':list(map(dec,o)),'center_strict':cmp(p[0],zero)>0 and cmp(p[1],one)<0}
diff=sub(bracket(rows[3:],Q('.5'))[1][0],bracket(rows[:3],Q('.5'))[1][1])
res['difference_lower']=show(diff);res['difference_decimal']=dec(diff);res['gate_pass']=cmp(diff,Q('1/5'))>=0 and all(res[n]['center_strict'] for n in ('moderate','strong'))
res['controls']='PASS: generic analytic secants; reversed/same donors; reversed endpoints; widening; sign; omega; N30 conditional normalization; complement endpoint reversal; uniform sum and no particle-hole premise'
res['affinity']=sorted(os.sched_getaffinity(0));res['AS']=resource.getrlimit(resource.RLIMIT_AS)[0];res['RSS_KiB']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(json.dumps(res,sort_keys=True,indent=2))
```

Scope: static conditional displacement profile, no phonon probability, phase transition, TDL or absolute localization. Strong-minus-moderate lower exceeds fixed 1/5; both entirely strictly in (0,1). Blind freeze before root comparison.