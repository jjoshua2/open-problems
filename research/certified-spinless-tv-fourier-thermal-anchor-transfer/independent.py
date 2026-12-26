import ast,json,sys,base64,zlib,hashlib
from fractions import Fraction as F
x=json.load(sys.stdin)
source=ast.literal_eval(ast.parse(x[0]).body[2].value)
assert x[1].startswith(source.rstrip())
raw=zlib.decompress(base64.b64decode(x[2]))
assert len(raw)==151653 and hashlib.sha256(raw).hexdigest()=="9001dcacb52fd88e6f303ab79c257340a59c98945acc57e7502c23e4b817901d"
data=json.loads(raw);assert data['old']==x[3]['rows']
modes=[('historical',False),('dimension',True),('matching',True)]
keys=['historical','joint_exact_dimension','matching']
for typ in ('old','new'):
 s=source if typ=='old' else source.replace("1:F(-51507572943109,10**14)","1:F(-1217748933174571772731,2400000000000000000000)")
 ns={};exec(s.split('temps=list')[0],ns)
 for row in data[typ]:
  V,T=row['V'],F(row['T'])
  for (mode,joint),key in zip(modes,keys):
   cand=row[key];C0,C1,B=map(F,[cand['Cmin'],cand['Cmax'],cand['neg']])
   K=ns['E_lines'](V,T,mode);J=ns['lowlines'](V,joint)
   # feasible endpoints plus active supporting hyperplane (independent primal/dual optimality)
   assert 0<=C0<=C1<=1
   active0=(C0==0);active1=(C1==1)
   for a,b,_ in K:
    for p,q,_ in J:
     assert all(a+b*c>=p+q*c for c in (C0,C1))
     if a+b*C0==p+q*C0 and b>q:active0=True
     if a+b*C1==p+q*C1 and b<q:active1=True
   assert active0 and active1
   # min over C of max{0,(-Eupper+(V−2)C)/4}, feasibility at B
   lo,hi=C0,C1;constant=False
   for a,b,_ in K:
    p=-a/4;q=(F(V-2)-b)/4
    if q==0:
     assert p<=B
     constant|=(p==B)
    elif q>0:hi=min(hi,(B-p)/q)
    else:lo=max(lo,(B-p)/q)
   assert lo<=hi and B>=0
   if B>0 and not constant:
    assert lo==hi
    # if feasible interval is already a singleton due to C constraints, some affine line must be tight there
    assert any((-a+(V-2-b)*lo)/4==B for a,b,_ in K)
   assert F(cand['M2'])==max(0,1-8*C1) and cand['M2']==cand['strong_prob']
   assert cand['positive_bonds']==-(-(256*B).numerator//(256*B).denominator)
 print(typ,'all 111 x3 primal/dual checks PASS')
for V in (1,2,4):
 a=[(r,s)for r,s in zip(data['old'],data['new']) if r['V']==V]
 for key in keys:
  print(V,key,[(v,sum(F(r[key][v])!=F(s[key][v]) for r,s in a),sum(abs(F(r[key][v])-F(s[key][v]))>=F(1,1000) for r,s in a)) for v in ('Cmin','Cmax','neg','M2')])
