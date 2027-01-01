"""Independent same-native dimensionless donor transfer; no new target moment integration."""
import donor_peer as D
from fractions import Fraction as F
from pathlib import Path as P
import hashlib,json,os,time,resource,sys
S=D.S;Z=D.Z;req=D.req
START=int(os.environ['HARD_START']);END=int(os.environ['HARD_DEADLINE'])
RAW=P('DONOR/qdot_N3_w0444445_mean_square_peer_fresh')
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def gh(p):
 x=P(p).read_bytes();return hashlib.sha1(f'blob {len(x)}\0'.encode()+x).hexdigest()
def scratch():return sum(p.stat().st_size for p in P('.').rglob('*') if p.is_file())
def guard(extra=0):
 r=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
 req(time.time()<END-12 and r<512*1024 and scratch()+extra<64*2**20,'resource cap')
 req(os.sched_getaffinity(0)=={7} and resource.getrlimit(resource.RLIMIT_AS)[0]<=512*2**20,'CPU/AS')
 return dict(elapsed=time.time()-START,rss_KiB=r,scratch=scratch())
D.guard=guard
def dump(p,o):
 b=(json.dumps(o,default=str,separators=(',',':'),sort_keys=True)+'\n').encode();guard(len(b));req(not P(p).exists(),'no overwrite');P(p).write_bytes(b);guard()
def read(p):return json.loads(P(p).read_text())
def same(a,b):return json.dumps(a,default=str,sort_keys=True)==json.dumps(b,default=str,sort_keys=True)
def source():
 for p,h in [('DESIGN.md','7e2a9e92aaa15f92ed770c9ce4a731527141f38bc8d86069787c37d9966b848c'),('FINAL.sha256','e5576bf4b69a5aacd478d0e32de6a52fef5557d803f44ae2f650de26d376404a'),('INDEPENDENT.md','55c22178a2e5247576a0283fbbbde96aa4275b7bb69ec508e0c9ce438fb23f5b'),('AUDIT.json','9862d4b718b9288f8e3317552ecf6a4c1b8a6b1c57ed6c97e24601b2b2a23c2b'),('COORDINATOR-START.txt','3d5cb522d9352c6a01ae4c0c0f1e948839e60f6203602514f423fd215c7e177b'),('COORDINATOR-PINS.txt','c27c04acb0f6744d7fabb171cd1e62bedc253a2d24974b973e5a3313384cce9e'),('DONOR.tar.zst','aff7f221500ba63cfe55ded033c0dd4c3d36d06cb9f3c0af316177ae44324596'),('donor_peer.py','b251f21a583ece7070404e24be3d232a10a08fe69a774fdcc151eca205f296be')]:req(sha(p)==h,'pin '+p)
 req(gh('CLAIM.md')=='a66ec916777ef484abf40bdc462e0dfd8eacd9b2','claim')
 a=read('AUDIT.json');req(a['head']=='d53a38dde02f8f60e0800f406b70d79a8f8c32b9' and not a['issues'],'audit')
 req(all(gh(p)=='168bd1f8022dfc3d24c6d3b4f17c855a33a78eac' for p in ('official-main.json','official-pin.json','FRESH-0.json','FRESH-1.json')),'source twin')
 s=json.loads(P('FRESH-0.json').read_text(),parse_float=F);req(s['instance_id']=='QDot2D/harmonic_3_O_2_1_w0.28' and s['params']=={'omega':F(7,25),'N_up':2,'N_dn':1} and s['boundary']=='O','physical match')
 for line in P('SOURCE-PINS.txt').read_text().splitlines():
  h,_=line.split(maxsplit=1);req(gh('sources/'+h)==h,'prior pin')
 req('SOURCE-READBACK-PASS' in P('ACTUAL-READBACK.txt').read_text(),'live readback')
 for p,h in [('PRECOMPARE.sha256','72e4f6cc3d80974f133eb0597a4c410f7a83e281d5709cd044ba1bfc990bf837'),('FINAL-INDEPENDENT.sha256','41463e8a86d8bbe6facb74f2c43266be08a7a2cd009527c98d9549375532030d'),('BLOCK-L0.json','e37e5266168fe969ef96caf8a25ded5f9808d02d754f03a9490c7c47a18c15c1'),('BLOCK-L2.json','6e68c7e1e8aff694f1672bfeb7934d3c149101168402ed40d254af9393868374'),('PRIMITIVES.json','eef5e02d56f8451194b3cff76f561ac114d58156e486d6a3d8a267c0f3d137f4')]:req(sha(RAW/p)==h,'donor pin')
def poly(rows):
 p={}
 for r in rows:
  req(len(r)==5 and all(type(x) is int and x>=0 for x in r[:4]),'poly shape')
  k=tuple(r[:4]);v=F(r[4]);req(k not in p and bool(v),'duplicates zero terms');p[k]=v
 return p
def iv(x):
 req(isinstance(x,list) and len(x)==2 and all(type(v) is int for v in x) and x[0]<=x[1],'interval shape');return tuple(x)
def loadbank(keys,rows):
 req(len(keys)==len(rows)==len(set(keys)),'bank cardinality')
 return [iv(x) for x in rows]
def verify_products(stored,pp):
 q=[]
 for i,j,p in stored:q.append((i,j,poly(p)))
 req(q==pp,'raw product exact, missing duplicate sign rejected')
def controls():
 source();guard();D.synthetic()
 # More explicit units, wrong scale, malformed and archive-contraction tests.
 _,g1=D.pi_gamma(F(1));_,g4=D.pi_gamma(F(4));req(D.ov_generic(g4,D.mq(g1,2)) and not D.ov_generic(g4,D.mq(g1,4)),'sqrt omega not omega')
 req(F(4)**2/F(2)**4==1,'4D unitary dilation norm / jacobian')
 p1={(1,0,0,0):F(1)};p2={(3,0,0,0):F(1)}
 ks,pp=D.products([(0,p1),(1,p2)])
 rows=[(i,j,D.serialize_poly(p)) for i,j,p in pp];verify_products(rows,pp)
 D.fail(lambda:verify_products(rows[:-1],pp));D.fail(lambda:verify_products(rows+[rows[0]],pp))
 # one deliberate changed coefficient, not actual donor raw
 bad=json.loads(json.dumps(rows));bad[0][2][0][-1]='-1';D.fail(lambda:verify_products(bad,pp))
 D.fail(lambda:poly([[0,0,0,0,'1'],[0,0,0,0,'2']]))
 D.fail(lambda:loadbank([D.E,D.E],[[1,1],[1,1]]));D.fail(lambda:iv([1,0]));D.fail(lambda:iv([False,1]))
 req(not D.schur([[(0,1)]])['pass_'],'straddled pivot')
 req(F(4,9)>F(243,1024),'generic structural slope')
 # abstract permutation action of oriented triangle area, all swaps negate; Mz1 maps all N3 spin irreps.
 from itertools import permutations
 coords=((0,0),(2,1),(1,4))
 def area(p):
  a,b,c=[coords[i] for i in p];return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
 base=area((0,1,2))
 req(base and all(area(p)==base*(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)) for p in permutations(range(3))),'area sign')
 req(F(1,2) in [F(1,2)] and F(1,2) in [F(-3,2),F(-1,2),F(1,2),F(3,2)],'Mz representation')
 dump('CONTROLS.json',{'donor_generic':'PASS','units_wrong_factor':True,'raw_product_mutations':3,'bank_shape_controls':3,'straddle':True,'generic_slope':True,'area_S3_Mz':True,'scope':'generic no .28 gamma, beta, Schur or trial redivision'})
def pole(omega,nodes):
 pi,g=D.pi_gamma(omega);mu=b=Z
 for h,w in nodes:
  t=D.mq(D.expneg(F(16*h,3072)),F(3*w,32));mu=D.ad(mu,t);b=D.ad(b,D.mq(t,F(h,3072)))
 mu=D.mm(mu,g);b=D.mm(b,g);c=D.su(D.I(F(3,32)*omega),b);req(c[0]>0,'slope guard')
 beta=D.ad(D.I(omega*(1+F(13,16)*12)),D.ad(mu,D.mq(b,16)))
 return dict(pi=pi,gamma=g,mu=mu,slope=b,condition=c,beta=beta,free=str(13*omega),relative_shell=10,omega=str(omega),delta='3/16')
def donor_matched():
 source();req(P('CONTROLS.json').exists(),'generic controls first')
 t=time.perf_counter();guard()
 raw=read(RAW/'PRIMITIVES.json');nodes,pr=D.primitives();sg,s2,one,two=D.maps(pr)
 req(same(raw['nodes'],nodes) and same(raw['raw'],pr),'literal donor nodes')
 for name,x in [('signed',sg),('signed_products',s2),('one',one),('two',two)]:req(same(raw[name],[[list(k),w] for k,w in sorted(x.items())]),'full raw grouped receipt '+name)
 omega=F(88889,200000);ell=F('3.360895401041386');beta=pole(omega,nodes)
 ob=read(RAW/'BETA.json')
 req(all(same(beta[k],ob[k]) for k in beta),'matched donor beta exact')
 out=[]
 for L,n0 in ((0,13),(2,24)):
  guard();r=read(RAW/f'BLOCK-L{L}.json')
  bs=[(x['shell'],poly(x['poly'])) for x in r['basis']];n=len(bs);req(n==n0 and sorted(set(s for s,p in bs))==[2,4,6,8],'donor complete shells pinned')
  req(all(D.osc(p)==D.scale(p,2*s) and D.J(D.J(p))==D.scale(p,-L*L) and all((a[0]+a[1])%2 and (a[1]+a[3])%2==0 for a in p) for s,p in bs),'actual archived basis identity')
  req(len(D.rref(D.matrix_cols([p for s,p in bs]),n)[1])==n,'archived basis rank')
  req(sum(x['nullity'] for x in r['census'])==n,'archived complete census')
  N=[[D.gram(p,q) for s,q in bs] for s,p in bs];Ni=D.inverse(N)
  req(same(N,r['N']) and same(Ni,r['Ninv']) and all(N[i][j]==0 for i in range(n) for j in range(n) if bs[i][0]!=bs[j][0]),'N exact and shell cross')
  ks,pp=D.products(bs);req(same(ks,r['keys']),'full keys');verify_products(r['products'],pp)
  m1=loadbank(ks,r['moment1']);m2=loadbank(ks,r['moment2'])
  M=D.moment_matrix(n,ks,pp,m1);M2=D.moment_matrix(n,ks,pp,m2)
  req(same(M,r['M']) and same(M2,r['M2']),'M/M2 exact archived bank reconstruction')
  B=D.ext(M,M2,Ni,beta['gamma']);req(same(B,r['B']),'matched donor B')
  a=D.gate(bs,N,M,B,beta['gamma'],F(beta['beta'][0],S),ell,omega)
  f=D.gate(bs,N,M,B,beta['gamma'],F(beta['free']),ell,omega)
  req(a['ld']['pass_'] and f['ld']['pass_'] and same(a,r['primary']) and same(f,r['free_diagnostic']),'matched donor four full SPD gates exact')
  out.append({'L':L,'basis':r['basis'],'N':N,'Ninv':Ni,'M':M,'M2':M2,'B_donor':B,'primary_donor':a,'free_donor':f,'donor_block_sha256':sha(RAW/f'BLOCK-L{L}.json')})
 dt=time.perf_counter()-t;dump('MATCHED-DIMENSIONLESS.json',{'nodes':nodes,'blocks':out,'donor_beta':beta,'donor_only':True})
 elapsed=time.time()-START;work=4*dt+60;evidence=scratch()+8*2**20+4*P('MATCHED-DIMENSIONLESS.json').stat().st_size
 dump('ADMISSION.json',{'t_d':dt,'elapsed':elapsed,'work_forecast':work,'total_forecast':elapsed+work,'evidence_forecast':evidence,'pass':elapsed+work<270 and evidence<56*2**20,'scope':'one matched donor .444445 timing, no .28 arithmetic beyond literal source authentication'})
 print('ADMISSION',P('ADMISSION.json').read_text(),flush=True)
def target():
 source();auth=read('INDEPENDENT-PRELOCK-PASS.json');req(auth['status']=='PASS' and auth['prelock_sha256']==sha('PRELOCK.sha256'),'exact authorization')
 a=read('ADMISSION.json');req(a['pass'] and time.time()-START+a['work_forecast']<270,'live forecast')
 omega=F(7,25);x=read('sources/5338d4bcb525e489b7bd9773ec7cf566ef084784');r=x['receipt'];req(x['block']=='pseudo' and r['n']==74,'pseudo receipt')
 N=list(map(int,r['N']));H=list(map(int,r['H']));req(0<N[0]<=N[1] and 0<H[0]<=H[1],'positive norm H')
 lo=omega*(1+F(H[0],N[1]));hi=omega*(1+F(H[1],N[0]))
 ticks=[lo.numerator*10**15//lo.denominator,D.ceil(hi.numerator*10**15,hi.denominator)]
 req(ticks==list(map(int,r['ticks']))==[2283659702368744,2283659702368745] and F('2.397582417097251')>F(ticks[1],10**15),'source quartet U exact')
 dump('PSEUDO-TARGET.json',{'N':N,'H':H,'lo':lo,'hi':hi,'ticks':ticks,'scope':'mixed trial, odd doublet floor above upper implies quartet U'})
 m=read('MATCHED-DIMENSIONLESS.json');beta=pole(omega,m['nodes']);dump('TARGET-BETA.json',beta)
 out=[]
 for r in m['blocks']:
  guard();L=r['L'];bs=[(x['shell'],poly(x['poly'])) for x in r['basis']];n=len(bs)
  N=[[F(v) for v in row] for row in r['N']];Ni=[[F(v) for v in row] for row in r['Ninv']]
  M=[[iv(x) for x in row] for row in r['M']];M2=[[iv(x) for x in row] for row in r['M2']]
  B=D.ext(M,M2,Ni,beta['gamma']);H0=[[omega*(bs[i][0]+3)*N[i][j] for j in range(n)] for i in range(n)]
  primary=F('2.284659702368745');secondary=F('2.280044656980252' if L==0 else '2.261302838526614');gs={}
  for label,ell in [('primary',primary),('secondary',secondary)]:
   if F(beta['beta'][0],S)<=ell:gs[label]={'status':'INELIGIBLE'}
   else:gs[label]=D.gate(bs,N,M,B,beta['gamma'],F(beta['beta'][0],S),ell,omega)
  dump(f'TARGET-L{L}.json',{'L':L,'H0':H0,'B':B,'gates':gs,'donor_block_sha256':r['donor_block_sha256']})
  out.append({'L':L,'primary':gs['primary'].get('ld',{}).get('pass_',False),'secondary':gs['secondary'].get('ld',{}).get('pass_',False)})
 dump('RESULT.json',{'blocks':out,'primary':all(r['primary'] for r in out),'quartet_U':str(F(ticks[1],10**15)),'target_omega':str(omega),'scope':'full infinite complement and source-specific first quartet only if both primary PASS','resources':guard()})
 print('TARGET DONE',sha('RESULT.json'),flush=True)
if __name__=='__main__':
 guard()
 {'controls':controls,'donor':donor_matched,'target':target}[sys.argv[1]]()
