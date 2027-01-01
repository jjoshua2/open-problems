"""All actual tests use invented rational fixtures. No physical data file reads or target imports."""
from fractions import Fraction as F
from pathlib import Path as P
from itertools import permutations
import ast,copy,hashlib,json,math,os,resource,sys,time
import exact_math as X,ledger as L,generic_headers as H,generic_donor as D
from exact_math import req
ROOT=P(__file__).resolve().parent
START=int((ROOT/'START_EPOCH').read_text());HARD=START+600;LIMIT=32*2**20
def guard(extra=0):
 used=sum(p.stat().st_size for p in ROOT.rglob('*')if p.is_file())
 req(time.time()<HARD-8 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<512*1024 and resource.getrlimit(resource.RLIMIT_AS)[0]==512*2**20 and os.sched_getaffinity(0)=={7} and used+extra<LIMIT,'resource')
 return {'scratch_bytes':used,'peak_RSS_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'elapsed':time.time()-START}
D.guard=guard
OUT=[];CASES=[];DETAIL={};MUT=[]
ACTIVE_CASE=None
STREAM=ROOT/'OBSERVED-STREAM.jsonl'
SEQ=0
def normalize(x):
 # Exact Fraction text, deterministic integer-key representation, reject ambiguous / unsupported encoding.
 if type(x) is F:return str(x)
 if x is None or type(x) in (str,int,bool):return x
 if type(x) is float:
  req(math.isfinite(x),'nonfinite receipt');return x
 if type(x) in (tuple,list):return [normalize(v) for v in x]
 if type(x) is dict:
  out={}
  for k,v in x.items():
   req(type(k) in (str,int),'receipt key type')
   key=str(k);req(key not in out,'receipt key collision')
   out[key]=normalize(v)
  return out
 raise X.Invalid('unsupported receipt type '+type(x).__name__)
def canon(x):
 return json.dumps(normalize(x),ensure_ascii=True,sort_keys=True,separators=(',',':'),allow_nan=False).encode('utf-8')
def append_event(payload):
 global SEQ
 row=canon(dict(payload,seq=SEQ))+b'\n'
 guard(len(row));req(STREAM.is_file(),'stream not created')
 with STREAM.open('ab') as f:
  req(f.write(row)==len(row),'short receipt write');f.flush()
 SEQ+=1
 guard()
def case_event(group,case,detail=False,value=None):
 out={'event':'case','group':group,'case':case}
 if detail:out['detail']=value
 return out
def mutation_event(m):
 return {'event':'mutation','group':m['group'],'mutation':m}
def reconcile_stream():
 # Independent reconstruction from actual live result structures, not fabricated schema or saved event order.
 expected=[]; seen_detail=set(); j=0
 for g in OUT:
  gid=g['id'];expected.append({'event':'group','group':gid})
  for c in g['cases']:
   n=c['name']
   while j<len(MUT) and (MUT[j]['group'],MUT[j]['parent_case'])==(gid,n):
    m=MUT[j];req(m['status']=='REJECTED' and m['expected']==m['observed']==m['reason'],'mutation reason reconciliation')
    expected.append(mutation_event(m));j+=1
   has_detail=n in DETAIL
   if has_detail:
    req(n not in seen_detail,'ambiguous detail attribution');seen_detail.add(n)
   expected.append(case_event(gid,c,has_detail,DETAIL.get(n)))
 req(j==len(MUT) and seen_detail==set(DETAIL),'mutation or detail remainder')
 req(len({(m['group'],m['parent_case'],m['name']) for m in MUT})==len(MUT),'duplicate mutation receipt')
 raw=STREAM.read_bytes();req(raw.endswith(b'\n'),'partial final stream line')
 lines=raw.split(b'\n');req(lines.pop()==b'' and len(lines)==len(expected)==SEQ,'stream length')
 for i,(line,ev) in enumerate(zip(lines,expected)):
  req(bool(line),'empty stream event')
  observed=X.strict_json(line)
  req(line==canon(observed)==canon(dict(ev,seq=i)),'stream event mismatch '+str(i))
 return {'events':len(lines),'cases':sum(len(g['cases'])for g in OUT),'mutations':len(MUT),'sha256':hashlib.sha256(raw).hexdigest(),'verified':True}

def group(k):
 global CASES
 CASES=[];OUT.append({'id':k,'status':'PASS','cases':CASES});append_event({'event':'group','group':k})
def yes(name,fn,detail=False):
 global ACTIVE_CASE
 guard();req(ACTIVE_CASE is None,'nested positive receipt')
 ACTIVE_CASE=(OUT[-1]['id'],name)
 try:r=fn()
 finally:ACTIVE_CASE=None
 c={'name':name,'kind':'positive','status':'PASS'};CASES.append(c)
 if detail:DETAIL[name]=r
 append_event(case_event(OUT[-1]['id'],c,detail,r))
def no(name,expected,fn):
 guard()
 try:fn()
 except (ValueError,AssertionError,TypeError,KeyError,ZeroDivisionError)as e:
  req(str(e)==expected,'negative wrong rejection '+name+': '+str(e)+' != '+expected)
  c={'name':name,'kind':'negative','status':'REJECTED','expected':expected,'observed':str(e)};CASES.append(c);append_event(case_event(OUT[-1]['id'],c))
 else:raise X.Invalid('negative accepted '+name)
def eq(a,b,m):req(a==b,m)
def source_ast():
 def fn(t,k):return next(x for x in t.body if isinstance(x,ast.FunctionDef)and x.name==k)
 def parse(p):return ast.parse((ROOT/p).read_text())
 a=parse('PRIOR-adjacent-original.py');b=parse('PRIOR-adjacent.py')
 req(ast.dump(fn(a,'target'))==ast.dump(fn(b,'target')),'target AST')
 prior=parse('PRIOR-donor_native.py');new=parse('generic_donor.py')
 for x in new.body:
  if isinstance(x,ast.FunctionDef):req(ast.dump(x)==ast.dump(fn(prior,x.name)),'donor AST '+x.name)
 h=parse('PRIOR-source_headers.py');h2=parse('generic_headers.py')
 for x in h2.body:
  if isinstance(x,ast.FunctionDef):req(ast.dump(x)==ast.dump(fn(h,x.name)),'header AST '+x.name)
 future=fn(parse('exact_math.py'),'future_inherited_metadata')
 req(len(future.body)==1 and isinstance(future.body[0],ast.Return) and isinstance(future.body[0].value,ast.Call)and future.body[0].value.func.id=='frozen_record','same validator future path AST')
 return {'target_AST_sha256':hashlib.sha256(ast.dump(fn(a,'target')).encode()).hexdigest(),'generic_donor_functions':sum(isinstance(x,ast.FunctionDef)for x in new.body),'generic_header_functions':sum(isinstance(x,ast.FunctionDef)for x in h2.body),'future_call':'direct frozen_record(actual_read_values,reviewed_expected,externally_pinned_expected_sha)','scope':'source AST only'}
def run(raw,policy):
 group(L.IDS[0])
 def dilation(w,amp,lam,h0,eps,need):
  # four-dimensional coordinate Jacobian and normalized squared amplitude.
  req(w>0 and amp==w and amp**2/w**2==1,'amplitude');req(lam**2*w==1 and lam>0,'lambda');req(h0==w,'H0 scaling');req(w*eps>=need,'physical reserve')
  return {'omega':w,'amplitude':amp,'norm':amp**2/w**2,'H0_factor':h0,'scaled_C':lam,'physical_reserve':w*eps}
 yes('ratio4 normalization and scaled expectation',lambda:(dilation(F(1,9),F(1,9),3,F(1,9),F(1,5),F(1,50)),dilation(F(4,9),F(4,9),F(3,2),F(4,9),F(1,5),F(1,50))),True)
 for n,vals,msg in [('wrong lambda',(F(1,9),F(1,9),F(1,9),F(1,9),F(1,5),F(1,50)),'lambda'),('omitted amplitude',(F(1,9),1,3,F(1,9),F(1,5),F(1,50)),'amplitude'),('omitted H0',(F(1,9),F(1,9),3,1,F(1,5),F(1,50)),'H0 scaling'),('insufficient eps',(F(1,9),F(1,9),3,F(1,9),F(1,20),F(1,50)),'physical reserve'),('wrong reserve units',(F(1,9),F(1,9),3,F(1,9),F(1,450),F(1,50)),'physical reserve')]:no(n,msg,lambda vals=vals:dilation(*vals))
 group(L.IDS[1])
 fixture={'block':'x','model':'Toy','lattice':'shape','boundary':'O','Nup':2,'Ndn':1,'omega':F(1,9),'label':'left','digest':'abc','affine':'a'}
 def source(x,endpoints):
  req(type(x)is list and len(x)==1,'missing/duplicate source');req(x[0]==fixture,'source binding');req(endpoints==[('left',F(1,9)),('right',F(4,9))],'endpoint order/label')
 ep=[('left',F(1,9)),('right',F(4,9))]
 yes('synthetic complete source and independent endpoint order',lambda:source([fixture],ep))
 for k in fixture:
  y=dict(fixture);y[k]='mutation';no('wrong '+k,'source binding',lambda y=y:source([y],ep))
 no('missing','missing/duplicate source',lambda:source([],ep));no('duplicate','missing/duplicate source',lambda:source([fixture,fixture],ep));no('swapped endpoints','endpoint order/label',lambda:source([fixture],ep[::-1]))
 yes('exact historical source AST binding only',source_ast,True)
 group(L.IDS[2])
 plain={'N':['100','101'],'H':['202','203'],'ticks':['1','2']}
 toy={'block':'pseudo','receipt':{'n':74,'count':2775,'primitive':8310,'scale':str(10**120),**plain}}
 ray={'block':'pseudo','n':74,'ray':dict(plain)}
 def header_valid():
  b=H.validate_header('b','pseudo',toy,10**120);a=H.validate_header('a','pseudo',ray,10**150);old=H.directed_redivide(F(3,7),b[1],b[2]);req(old[0]<=old[1] and old[2][0]<=old[2][1],'directed redivision');return {'standalone':b[1:],'ray':a[1:],'quotient':old}
 yes('synthetic standalone120 and ray150 valid headers and old-style quotient directions',header_valid,True)
 for name,k,v,msg in [('standalone wrong 125 scale','scale',str(10**125),'standalone exact raw scale'),('standalone bool scale','scale',True,'standalone exact raw scale'),('header reversed N','N',['101','100'],'raw endpoint positive/order'),('header zero N','N',['0','1'],'raw endpoint positive/order'),('header decimal H','H',['1.0','2'],'raw endpoint string grammar'),('header bool H','H',[False,'2'],'raw endpoint string grammar'),('header fraction tick','ticks',['1/2','2'],'raw endpoint string grammar'),('header leading zero tick','ticks',['01','2'],'raw endpoint string grammar'),('header plus tick','ticks',['+1','2'],'raw endpoint string grammar'),('header short tick','ticks',['1'],'raw endpoint string grammar'),('header reversed tick','ticks',['2','1'],'raw endpoint positive/order'),('header bool count','count',True,'standalone source count/primitive metadata'),('header string primitive','primitive','8310','standalone source count/primitive metadata'),('header wrong n','n',128,'standalone source count/primitive metadata')]:
  z=copy.deepcopy(toy);z['receipt'][k]=v;no(name,msg,lambda z=z:H.validate_header('b','pseudo',z,10**120))
 z=copy.deepcopy(toy);z['receipt'].pop('scale');no('header missing scale','standalone exact raw scale',lambda:H.validate_header('b','pseudo',z,10**120))
 z=copy.deepcopy(toy);z['ray']=dict(plain);no('header duplicate wrapper','standalone wrapper',lambda:H.validate_header('b','pseudo',z,10**120))
 z=copy.deepcopy(toy);z['block']='m1';no('header wrong block','raw block',lambda:H.validate_header('b','pseudo',z,10**120))
 no('external wrong scale','known raw source scale',lambda:H.validate_header('b','pseudo',toy,10**125))
 z=copy.deepcopy(ray);z['ray']['scale']=str(10**150);no('ray embedded scale','ray wrapper and producer-owned scale',lambda:H.validate_header('a','pseudo',z,10**150))
 z=copy.deepcopy(ray);z['receipt']=dict(plain);no('ray duplicate wrapper','ray wrapper and producer-owned scale',lambda:H.validate_header('a','pseudo',z,10**150))
 z=copy.deepcopy(ray);z['n']=128;no('ray wrong n','ray source n',lambda:H.validate_header('a','pseudo',z,10**150))
 z=copy.deepcopy(ray);z.pop('ray');no('ray absent wrapper','ray wrapper and producer-owned scale',lambda:H.validate_header('a','pseudo',z,10**150))
 no('duplicate wrapper','duplicate JSON field x',lambda:H.strict_json('{"x":1,"x":2}'));no('nonfinite','invalid constant',lambda:H.strict_json('{"x":NaN}'))
 rawtoy=b'invented source bytes';h=H.gh_bytes(rawtoy)
 def check_raw(b,expected):req(H.gh_bytes(b)==expected,'wrong-synthetic-raw-digest')
 check_raw(rawtoy,h);no('wrong synthetic raw bytes digest','wrong-synthetic-raw-digest',lambda:check_raw(rawtoy+b'!',h))
 def quotients():
  w=F(3,7);N=(100,101);H0=(202,203);v=H.directed_redivide(w,N,H0)
  req(v==H.directed_redivide(w,tuple(x*10 for x in N),tuple(x*10 for x in H0)) and v!=H.directed_redivide(w,N,tuple(x*10 for x in H0)),'quotient unit controls')
  return v
 yes('common scale cancels and unequal scale changes quotient',quotients,True)
 def ticks(a,b,up,down,role,nu,hu):
  req(up==-((-a.numerator*10)//a.denominator),'upper ceil');req(down==b.numerator*10//b.denominator,'lower floor');req(role=='source' and nu==hu==100,'scale/role')
 yes('ceil upper floor lower independent exact',lambda:ticks(F(1,3),F(2,3),4,6,'source',100,100))
 for n,u,l,role,nu,hu,msg in [('floor upper',3,6,'source',100,100,'upper ceil'),('ceil pole',4,7,'source',100,100,'lower floor'),('one tick',5,6,'source',100,100,'upper ceil'),('wrong role',4,6,'other',100,100,'scale/role'),('unequal units',4,6,'source',100,10,'scale/role'),('common wrong scale',4,6,'source',10,10,'scale/role')]:no(n,msg,lambda u=u,l=l,role=role,nu=nu,hu=hu:ticks(F(1,3),F(2,3),u,l,role,nu,hu))
 expected=X.strict_json((ROOT/'TOY-EXPECTED-METADATA.json').read_text())
 expected_sha='7d524572e01828ea32150f95e3745e63ff42720f87f56cea3f9d0a6712ab69b5'
 observed={'source_role':'toy_source','source_digest':hashlib.sha256((ROOT/'TOY-SOURCE.txt').read_bytes()).hexdigest(),'scale':'1000','A':'124','C':'-92','pole':'1.125'}
 def meta(z):return X.future_inherited_metadata(z,expected,expected_sha)
 yes('same pure future frozen metadata validator and external expected digest',lambda:meta(observed),True)
 mutval={'source_role':'toy_wrong','source_digest':'b'*64,'scale':'100','A':'125','C':'-91','pole':'1.126'}
 for k in expected:
  z=dict(expected);z[k]=mutval[k];no('metadata mutate '+k,'metadata-mismatch',lambda z=z:meta(z))
 z=dict(expected);z['A']='123';no('metadata A tick minus one','metadata-mismatch',lambda:meta(z));z=dict(expected);z['C']='-93';no('metadata C tick minus one','metadata-mismatch',lambda:meta(z))
 z=dict(expected);z.pop('A');no('metadata missing affine','metadata-fields',lambda:meta(z));z=dict(expected,extra='x');no('metadata extra field','metadata-fields',lambda:meta(z))
 no('metadata duplicate field','duplicate-field',lambda:X.strict_json('{"A":"1","A":"2"}'));no('metadata nonfinite','nonfinite',lambda:X.strict_json('{"A":NaN}'));no('metadata wrong expected pin','expected-pin',lambda:X.frozen_record(expected,expected,'0'*64))
 for name,k,val,msg in [('metadata malformed scale','scale','01','metadata-scale'),('metadata invalid tick','A','+1','metadata-tick-grammar'),('metadata invalid source hash','source_digest','bad','metadata-source'),('metadata invalid pole','pole','nan','metadata-pole-grammar')]:
  z=dict(expected);z[k]=val;no(name,msg,lambda z=z:meta(z))
 group(L.IDS[3])
 def chord():
  vals=tuple(X.spectrum(x)for x in (F(0),F(1,2),F(1)));req(vals==((0,1),(F(1,2),F(1,2)),(0,1)),'spectrum');y=X.validate_bound(F(1,2),X.chord(F(1,2)),'lower');req(y==F(1,2) and X.chord(F(1,2))==0,'actual chord');return {'spectra':vals,'lower_chord_mid':0,'actual_middle':y}
 yes('exact two-dimensional bottom and valid lower chord',chord,True)
 yes('actual normalized e1 affine Rayleigh upper at three points',lambda:X.validate_trial(X.vec((1,0)),(F(0),F(1))),True)
 yes('actual normalized 3/5 4/5 affine Rayleigh upper at three points',lambda:X.validate_trial(X.vec((F(3,5),F(4,5))),(F(16,25),F(-7,25))),True)
 no('higher max not concave','eigenvalue-not-concave',lambda:X.validate_concavity('higher'))
 no('false lower chord as upper','spectral-bound-direction',lambda:X.validate_bound(F(1,2),X.chord(F(1,2)),'upper'))
 no('incorrect affine coefficients','affine-rayleigh-mismatch',lambda:X.validate_trial(X.vec((1,0)),(F(0),F(0))))
 no('direct false trial upper below spectrum','spectral-bound-direction',lambda:X.validate_bound(F(1,2),F(1,4),'upper'))
 no('unnormalized fixed trial','trial-normalization',lambda:X.trial_line(X.vec((1,1))))
 yes('positive normalized weighted mixed energies and separated competitor',lambda:X.mixed(F(3,4),2,6,3),True)
 no('absent','nonzero-mixture',lambda:X.mixed(0,2,6,6));no('too low','competitor-not-separated',lambda:X.mixed(F(3,4),6,2,5));no('claim pure','unprojected-not-pure',lambda:X.mixed(F(3,4),2,6,3,True));no('wrong weighted expectation','mixed-weighted-expectation',lambda:X.mixed(F(3,4),2,6,4))
 group(L.IDS[4])
 pts=[(0,0),(1,0),(0,1)]
 def area(p):
  a,b,c=[pts[i]for i in p];return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
 signs=[X.parity(p)for p in permutations(range(3))]
 def altern(s):req(s==[area(p)for p in permutations(range(3))],'alternating exchange sign')
 yes('six permutations of signed triangle',lambda:altern(signs));no('alter sign','alternating exchange sign',lambda:altern(signs[:-1]+[-signs[-1]]))
 yes('K1 exact Jacobi exchange and one complex line per L sign with reflection COM0',X.K1,True)
 no('K0','K0-or-wrong-K',lambda:X.K1(K=0));no('symmetric v direction','K1-exchange-symmetric',lambda:X.K1(which='v'));no('missing sign','K1-sign-reflection-COM',lambda:X.K1(signs=(-1,)));no('wrong COM','K1-sign-reflection-COM',lambda:X.K1(com=1))
 yes('K2 complete rotation invariant polynomial rank and all six permutation actions, harmonic sign area and exact spin S2',X.K2,True)
 no('symmetric quadratic','K2-not-alternating',lambda:X.K2(choice=0));no('area doublet','K2-not-doublet',lambda:X.K2(spin=F(3,4)));no('K2 wrong inversion parity','K2-inversion-even',lambda:X.K2(par=-1));no('K2 wrong reflection','K2-reflection-odd',lambda:X.K2(reflection=1));no('K2 wrong L','K2-L0',lambda:X.K2(L=2))
 def full_spin(known):
  x=X.K2();req(set(known)==set(x['spin_eigenvalues']) and len(x['spin_standard'])==2,'complete-spin-irreps');return x['spin_eigenvalues']
 yes('complete spin irreps and standard complement',lambda:full_spin([F(15,4),F(3,4)]),True);no('missing quartet','complete-spin-irreps',lambda:full_spin([F(3,4)]))
 e=X.eye(3)
 yes('finite D exact compression and codimension-one minmax',lambda:X.codim([e[0]],[e[1],e[2]],2),True)
 def wrong_compression():
  w=X.vec((1,-1,0));req(X.ray(X.D,w)==F(-1,2),'explicit wrong-direction Rayleigh');return X.codim([X.vec((1,1,0))],[w,e[2]],2)
 no('wrong finite removed direction','codim-shift-not-PSD',wrong_compression)
 no('removed zero directions','codimension-one',lambda:X.codim([], [e[1],e[2]],2));no('removed two directions','codimension-one',lambda:X.codim([e[0],e[1]],[e[2]],2))
 no('nonorthogonal complement','orthogonal-complement',lambda:X.codim([e[0]],[e[0],e[2]],2));no('interacting removal','fixed-comparison-not-interacting',lambda:X.codim([e[0]],[e[1],e[2]],2,'interacting'))
 yes('m2 and m3 n0 n1 n2 radial exact levels',lambda:(X.radial(2,[0,1,2],[0],1),X.radial(3,[0,1,2],[0],1)),True)
 no('radial remove zero','radial-remove-n0',lambda:X.radial(2,[0,1,2],[],1));no('radial remove two','radial-remove-n0',lambda:X.radial(2,[0,1,2],[0,1],1));no('wrong radial n1','radial-first-exterior-n1',lambda:X.radial(2,[0,1,2],[0],0));no('wrong m','radial-m-index',lambda:X.radial(4,[0,1,2],[0],1));no('wrong radial sequence','radial-n-sequence',lambda:X.radial(2,[0,2,3],[0],1))
 group(L.IDS[5])
 keys=['L4','COM','s2','s3','ground']
 def comp(x,blocks,com,m,k):
  req([a for a,b in x]==keys,'all scalar keys');req(all(b[0]>0 and b[0]<=b[1]for a,b in x),'strict intervals');req(blocks==[0,2],'both sectors');req(com==1,'COM +1');req(m==4 and k>=3,'m4 full exterior')
 good=[(k,(1,2))for k in keys]
 yes('complete high angular and COM sectors',lambda:comp(good,[0,2],1,4,3))
 for j in range(len(keys)):no('missing '+keys[j],'all scalar keys',lambda j=j:comp(good[:j]+good[j+1:],[0,2],1,4,3))
 no('unknown key','all scalar keys',lambda:comp(good+[('unknown',(1,2))],[0,2],1,4,3));no('duplicate key','all scalar keys',lambda:comp(good+[good[0]],[0,2],1,4,3));no('zero margin','strict intervals',lambda:comp([('L4',(0,2))]+good[1:],[0,2],1,4,3));no('straddling','strict intervals',lambda:comp([('L4',(-1,2))]+good[1:],[0,2],1,4,3));no('only L0','both sectors',lambda:comp(good,[0],1,4,3));no('wrong COM','COM +1',lambda:comp(good,[0,2],0,4,3));no('m3','m4 full exterior',lambda:comp(good,[0,2],1,3,3));no('wrong cutoff','m4 full exterior',lambda:comp(good,[0,2],1,4,2))
 group(L.IDS[6])
 yes('complete inherited donor synthetic actual invocation',D.synthetic)
 yes('positive full exterior 2x2 Gram matrix with nonzero coupling',X.exterior,True)
 no('omit exterior','full-projection-exterior',lambda:X.exterior(omit=True))
 no('omit covariance factor','full-projection-exterior',lambda:X.exterior(unweighted=True))
 no('wrong offdiag exterior','full-projection-exterior',lambda:X.exterior(perturb=1))
 def pole(a,b,ell,ends,actual,lower,slope,delta,b0,intercept):
  req(ends==(F(1),F(2)),'lambda endpoints');req(a==intercept==3 and b==2,'common beta intercept/slope')
  req(actual==tuple(a+b*x for x in ends),'common affine beta');req(all(v-e>0 for v,e in zip(actual,ell)),'positive pole gap')
  req(lower<=b,'downward coefficient');req(ends[-1]*b0<delta/2,'strict slope');req(slope==16*b0,'16b0')
 base=(3,2,(1,1),(F(1),F(2)),(5,7),2,F(16,10),1,F(1,10),3)
 yes('common positive affine denominator and strict slope',lambda:pole(*base))
 for n,idx,val,msg in [('wrong beta intercept',0,4,'common beta intercept/slope'),('wrong beta slope',1,3,'common beta intercept/slope'),('zero pole gap',2,(5,1),'positive pole gap'),('negative pole gap',2,(6,1),'positive pole gap'),('wrong lambda endpoint',3,(F(1),F(3)),'lambda endpoints'),('endpoint specific beta',4,(5,8),'common affine beta'),('upward pole coefficient',5,3,'downward coefficient'),('omit 16b0',6,0,'16b0'),('slope equality',8,F(1,4),'strict slope'),('slope too high',8,F(1,3),'strict slope'),('wrong second intercept',9,4,'common beta intercept/slope')]:
  z=list(base);z[idx]=val;no(n,msg,lambda z=z:pole(*z))
 def interp():
  r=X.interpolation();req(r['f_chord_minus_mid']==F(1,60) and r['difference']==X.sc(X.B,F(1,60)) and r['difference'][0][1]==F(1,60),'explicit B/60');req(X.mm(X.N,X.H0)!=X.mm(X.H0,X.N),'noncommuting matrices');return r
 yes('exact coupled noncommuting endpoint matrices and B/60 interior Loewner PSD',interp,True)
 def identity():
  rows=[]
  for a,b in ((F(2),F(3)),(F(0),F(3)),(F(3),F(-1))):
   for t in (F(0),F(1,7),F(1,2),F(5,6),F(1)):
    rows.append((a,b,t,X.convex_identity(F(1),F(2),t,a,b)))
  return {'symbolic':X.convex_symbolic(), 'rational_instances':rows}
 yes('quadratic over affine algebra for arbitrary rational weights and a=0 limit',identity,True)
 no('lambda not square','quadratic-over-affine-identity',lambda:X.convex_identity(F(1),F(2),F(1,2),F(2),F(3),1))
 no('reverse coupling sign','Loewner-difference-not-PSD',lambda:X.interpolation(sign=1));no('wrong x/d Loewner','Loewner-difference-not-PSD',lambda:X.interpolation(power=1))
 no('offdiag coupling perturbation','Loewner-difference-not-PSD',lambda:X.interpolation(perturb=F(1,10)));no('nonPSD B','non-PSD-exterior',lambda:X.interpolation(B0=X.mat(((1,2),(2,1)))))
 no('zero denominator','nonpositive-pole',lambda:X.interpolation(a=-1,b=1));no('negative denominator','nonpositive-pole',lambda:X.interpolation(a=-2,b=1))
 def pivot(x,reason):
  r=D.schur(x);req(not r['pass_'] and r['index']==0 and r['kind']==('strict negative' if reason=='negative-pivot' else 'unresolved'),'unexpected donor pivot semantics')
  raise X.Invalid(reason)
 no('negative pivot','negative-pivot',lambda:pivot([[D.I(-1)]],'negative-pivot'));no('straddle','nonpositive-or-straddled-pivot',lambda:pivot([[(0,1)]],'nonpositive-or-straddled-pivot'))
 def badgram():
  try:D.inverse([[F(1),F(1)],[F(1),F(1)]])
  except AssertionError as e:
   req(str(e)=='Gram SPD','unexpected Gram rejection');raise X.Invalid('singular-gram')
  raise X.Invalid('singular malformed fixture unexpectedly accepted')
 no('singular Gram','singular-gram',badgram)
 group(L.IDS[7])
 def gate(auth,expected,elapsed,work,cap,prior):
  req(auth==expected,'auth exact');req(elapsed+work<270,'forecast');req(cap<56*2**20,'evidence cap');req(not prior,'no prior target')
 yes('synthetic launch prerequisites',lambda:gate('abc','abc',100,60,1000,False))
 no('stale auth','auth exact',lambda:gate('bad','abc',100,60,1000,False));no('strict cutoff','forecast',lambda:gate('abc','abc',210,60,1000,False));no('evidence cap','evidence cap',lambda:gate('abc','abc',100,60,56*2**20,False));no('prior output','no prior target',lambda:gate('abc','abc',100,60,1000,True))
 schema=L.load_schema(raw,policy)
 # Independent fabricated syntactic fixture, NOT OUT and not a claimed result of any mathematical test.
 fabricated=[]
 for g in schema['groups']:
  fake=[]
  for e in g['cases']:
   c={'name':e['name'],'kind':e['kind'],'status':'PASS' if e['kind']=='positive' else 'REJECTED'}
   if e['kind']=='negative':c.update(expected=e['expected'],observed=e['expected'])
   fake.append(c)
  fabricated.append({'id':g['id'],'status':'PASS','cases':fake})
 def schcheck(z):return L.validate(z,raw,policy)
 yes('independent fabricated ledger whole strict schema validation',lambda:schcheck(fabricated),True)
 def mutate(label,z,reason,sha=policy):
  try:L.validate(z,raw,sha)
  except X.Invalid as e:
   req(str(e)==reason,'mutation wrong reason '+label+':'+str(e))
   req(ACTIVE_CASE is not None,'mutation outside actual positive fixture')
   gid,parent=ACTIVE_CASE
   m={'name':label,'status':'REJECTED','reason':str(e),'expected':reason,'observed':str(e),'group':gid,'parent_case':parent}
   MUT.append(m);append_event(mutation_event(m))
  else:raise X.Invalid('schema accepted '+label)
 def every_case(kind):
  ct=0
  for i,g in enumerate(fabricated):
   for j,c in enumerate(g['cases']):
    z=copy.deepcopy(fabricated);cs=z[i]['cases'];v=cs[j]
    if kind=='delete':cs.pop(j);reason='ledger-case-count'
    elif kind=='duplicate':cs.insert(j,dict(v));reason='ledger-case-count'
    elif kind=='status':v['status']='REJECTED' if v['status']=='PASS'else 'PASS';reason='ledger-case-status'
    elif kind=='kind':v['kind']='negative'if v['kind']=='positive'else 'positive';reason='ledger-case-kind'
    elif kind=='missing':
     for field in c:
      zz=copy.deepcopy(fabricated);zz[i]['cases'][j].pop(field);mutate(f'missing:{i}:{j}:{c["name"]}:{field}',zz,'ledger-case-fields');ct+=1
     continue
    elif kind=='overscope':v['extra']='bad';reason='ledger-case-fields'
    elif kind=='expected':
     if c['kind']!='negative':continue
     v['expected']='forged';reason='ledger-expected-reason'
    elif kind=='observed':
     if c['kind']!='negative':continue
     v['observed']='forged';reason='ledger-observed-reason'
    mutate(f'{kind}:{i}:{j}:{c["name"]}',z,reason);ct+=1
  req(ct>0,'no schema mutations');return ct
 def every_group(kind):
  for i,g in enumerate(fabricated):
   z=copy.deepcopy(fabricated)
   if kind=='delete':z.pop(i)
   else:z.insert(i,copy.deepcopy(g))
   mutate(f'{kind}-group:{i}:{g["id"]}',z,'ledger-group-count')
  return len(fabricated)
 yes('each individual case deletion rejected',lambda:every_case('delete'),True)
 yes('each group deletion rejected',lambda:every_group('delete'),True)
 yes('each individual case duplicate rejected',lambda:every_case('duplicate'),True)
 yes('each group duplicate rejected',lambda:every_group('duplicate'),True)
 for name,k in [('each individual status forgery rejected','status'),('each individual kind forgery rejected','kind'),('each individual missing field rejected','missing'),('each individual overscope extra field rejected','overscope'),('each negative expected reason forged rejected','expected'),('each negative observed reason forged rejected','observed')]:yes(name,lambda k=k:every_case(k),True)
 def one(name,reason,fn,sha=policy):
  z=copy.deepcopy(fabricated);fn(z);mutate(name,z,reason,sha)
 def same_kind_swap(z):
  cs=z[0]['cases']
  req(cs[1]['kind']==cs[2]['kind']=='negative' and cs[1]['name']!=cs[2]['name'] and set(cs[1])==set(cs[2]),'same-kind fixture precondition')
  cs[1],cs[2]=cs[2],cs[1]
 def mixed_kind_reverse(z):
  cs=z[0]['cases']
  req(cs[0]['kind']=='positive' and cs[-1]['kind']=='negative' and set(cs[0])!=set(cs[-1]),'mixed-kind fixture precondition')
  cs.reverse()
 for name,reason,fn in [('unknown case name rejected','ledger-case-name',lambda z:z[0]['cases'][0].update(name='unknown')),('wrong group name rejected','ledger-group-order',lambda z:z[0].update(id='unknown')),('same-kind reordered cases rejected','ledger-case-name',same_kind_swap),('mixed-kind reordered cases rejected','ledger-case-fields',mixed_kind_reverse),('reordered groups rejected','ledger-group-order',lambda z:z.reverse()),('empty ledger rejected','ledger-group-count',lambda z:z.clear()),('malformed group status rejected','ledger-group-status',lambda z:z[0].update(status=False)),('positive with negative metadata rejected','ledger-case-fields',lambda z:z[0]['cases'][0].update(expected='wrong',observed='wrong')),('missing group field rejected','ledger-group-fields',lambda z:z[0].pop('status')),('overscope group field rejected','ledger-group-fields',lambda z:z[0].update(extra='bad'))]:yes(name,lambda name=name,reason=reason,fn=fn:one(name,reason,fn))
 yes('changed external schema digest rejected',lambda:one('changed external schema digest rejected','schema-digest',lambda z:None,'0'*64))
 complete=L.validate(OUT,raw,policy);req(complete['groups']==8 and complete['cases']==183,'complete group/case count');stream=reconcile_stream()
 return {'status':'PASS','scope':'unrelated exact generic engineering only; no physical proof, forward data, or historic bridge','schema_sha256':policy,'coverage':complete,'observed':OUT,'math_details':DETAIL,'schema_mutation_receipts':MUT,'schema_mutations':len(MUT),'stream':stream,'resources':guard()}
def main():
 req(len(sys.argv)==3,'arguments');prelock=sys.argv[1];policy=sys.argv[2]
 sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
 req(sha(ROOT/'PRELOCK.sha256')==prelock,'PRELOCK pin')
 req((ROOT/'AUTHORIZATION.txt').read_text()=='ROOT-GENERIC-ONLY\nPRELOCK '+prelock+'\nSCHEMA '+policy+'\n','root authorization')
 # All source/schema frozen before test; no target or endpoint file read.
 for row in (ROOT/'PRELOCK.sha256').read_text().splitlines():
  h,n=row.split('  ',1);req(sha(ROOT/n)==h,'frozen source mismatch '+n)
 raw=(ROOT/'required_cases.json').read_bytes()
 L.load_schema(raw,policy)
 guard()
 with STREAM.open('xb'):pass
 r=run(raw,policy);data=(json.dumps(normalize(r),ensure_ascii=True,indent=2,sort_keys=True,allow_nan=False)+'\n').encode();guard(len(data))
 with (ROOT/'RESULT.json').open('xb')as f:f.write(data)
 print('GENERIC PASS',r['coverage'],r['schema_mutations'],sha(ROOT/'RESULT.json'),flush=True)
if __name__=='__main__':main()
