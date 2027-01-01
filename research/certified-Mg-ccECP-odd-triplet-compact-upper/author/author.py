from radial import *
import angular
import mpmath as mp
from fractions import Fraction as F
from collections import Counter
def write(p,d):
 s=json.dumps(d,sort_keys=True,indent=2,default=str)+'\n';req(scratch()+len(s)<128*2**20,'serialization cap');Path(p).write_text(s)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def normmax(q):return max(map(abs,q))
def keystr(k):return json.dumps(k,separators=(',',':'))
def source_params():
 # exact literal coefficient rows, no source-side fitting
 return (F('6.048538'),F('2.796989'),F('2.547408'),F('12.097075'),F('-17.108313'),[[(F('5.936017'),F('6.428631')),(F('1.592891'),F('14.195491'))],[(F('1.583969'),F('3.315069')),(F('1.077297'),F('4.403025'))]])
def source_verify():
 req(sha('inputs/DESIGN.md')=='347d64e1a9f8e6e3b61915c83b0f57e376c049a126a29d68c0693578cf49251d','design')
 req(sha('inputs/post-audit.json')=='971e7a37ffea8da1e22979724a512cb423fdec2b579ab739b9a7f5c3a57a817d','audit')
 req(sha('inputs/independent-review/FINAL.sha256')=='c4beed131ad336bd3c465eebab6aae1dc39e4b4bdd2f2e8cb8307731eba6425d','review')
 P=Path('inputs/sources')
 g=lambda b:hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
 for n,h in [('official-source.json','22f0a8edc55482830b9ad652c262da1202093dcc'),('literal.json','47de56dd165149bedb1a3bd5a1eef1a93139b889'),('trials.json','4e3216be44c7f5f87aca0269e2cdb178496b3c87'),('p2.json','fd52556dbc87e8379baa5391e1f4dfe6ff55ec03'),('s2-parts.json','2bf2d08956777bec0cbcfdf8b0e5cf1985067a96'),('old-physical-s.json','75c337f6a66645c07f813d7ca45132cf4dfcb94c'),('old-physical-p.json','6e94ddf02633d9dcca53085d4f1e8adbad7fc5fc'),('old-triplet-author-rows.json','0fab5026c287eb1e8f3a5c1459da681b87e6e675')]:req(g((P/n).read_bytes())==h,'source blob '+n)
 for p in json.load(open(P/'s2-parts.json')):
  n=f"s2-q-start-{p['start']:04d}.json";req(g((P/n).read_bytes())==p['sha'],'s2 fragment')
 src=json.load(open(P/'official-source.json'));req(src['instance_id']=='Atom/Mg_q0_s0_none_ccecp' and src['n_electrons']==2 and src['params']['N_up']==src['params']['N_dn']==1 and src['params']['core_electrons']==10,'actual source')
 literal=(P/'literal.json').read_text().splitlines();i=literal.index('Mg nelec 10');req(literal[i+1:i+11]==['Mg ul','1 6.048538 2.000000','3 2.796989 12.097075','2 2.547408 -17.108313','Mg S','2 5.936017 6.428631','2 1.592891 14.195491','Mg P','2 1.583969 3.315069','2 1.077297 4.403025'],'literal coefficients')
def gram_spd(G):
 L=[];d=[]
 for i in range(len(G)):
  row=[]
  for j in range(i):row.append((G[i][j]-sum(row[k]*L[j][k]*d[k] for k in range(j)))/d[j])
  p=G[i][i]-sum(row[k]**2*d[k] for k in range(i));req(p>0,'Gram SPD');d.append(p);L.append(row+[F(1)])
 return d
def mixed_norm(P,nodes,den):return sum((integrate_exact(p,a,b) for p,a,b in zip(P,nodes,nodes[1:])),F(0))/F(U*den)
def calc_bank(nodes,q,plan,pars,receipt=False):
 cells,Gkeys,Hkeys,Rkeys=plan
 den=[normmax(v) for v in q];req(all(x>0 for x in den),'zero radial')
 P={xy:polys(q[xy[0]],q[xy[1]],nodes) for xy in Gkeys+list({x for a,b,k in Rkeys for x in (a,b)})}
 env=potential(nodes,pars)
 GG={};HH={};RR={};rr=[];hh=[]
 for a,b in Gkeys:GG[a,b]=mixed_norm(P[a,b],nodes,den[a]*den[b])
 for a,b,l in Hkeys:
  g,h,c=onebody(q[a],q[b],l,nodes,P[a,b],env,den[a]*den[b],receipt);req(g==GG[a,b],'radial norm mismatch');HH[a,b,l]=h
  if receipt:hh.append({'key':[a,b,l],'norm':g,'bounds':of(h),'chunks':c})
 for a,b,k in Rkeys:
  val,c=radial_pair(P[a],P[b],k,nodes,den[a[0]]*den[a[1]]*den[b[0]]*den[b[1]],receipt);RR[a,b,k]=val
  if receipt:rr.append({'key':[a,b,k],'bounds':of(val),'chunks':c})
 return GG,HH,RR,hh,rr
def form(cells,GG,HH,RR):
 n=1+max(j for i,j,*a in cells);G=[[F(0)]*n for _ in range(n)];H=[[(0,0)]*n for _ in range(n)]
 for i,j,gg,hh,rr in cells:
  g=sum((v*GG[a]*GG[b] for (a,b),v in gg.items()),F(0));h=(0,0)
  for (a,b),v in hh.items():h=add(h,scale(HH[a],v*GG[b]))
  for k,v in rr.items():h=add(h,scale(RR[k],v))
  G[i][j]=G[j][i]=g;H[i][j]=H[j][i]=h
 return G,H
def old_plan(plan):
 c=plan[0][0]
 req(c[0:2]==(0,0),'old parent index')
 gg,hh,rr=c[2:]
 gkeys=set(a for k in gg for a in k)|{b for a,b in hh}
 return [c],sorted(gkeys),sorted(a for a,b in hh),sorted(rr)
def controls():
 req(os.sched_getaffinity(0)=={7},'CPU affinity');req(resource.getrlimit(resource.RLIMIT_AS)[0]<=512*2**20,'AS cap')
 source_verify();angular.check();plan=angular.key_plan()
 req(len(plan[0])==21 and len(plan[3])==43 and Counter(k[2] for k in plan[3])=={0:15,1:21,2:6,3:1},'symbolic key census')
 # Generic origin polynomial control: ∫∫ x² y² kernel on [0,b]² = 2*b^5/(5(k+3)).
 for k in range(5):
  val,c=radial_pair([{2:F(1)}],[{2:F(1)}],k,[0,4])
  expect=F(2*4**5,5*(k+3)*U);req(of(val)[0]<=expect<=of(val)[1],'origin analytic')
 # Generic signed nonorigin test and reverse independent orientation symmetry
 for k in range(5):
  p=[{2:F(3)},{0:F(-2),1:F(1)},{0:F(1),2:F(-1,5)}]
  t=[{2:F(-2)},{0:F(4),1:F(-1)},{1:F(1,3)}];nodes=[0,2,4,6]
  a,_=radial_pair(p,t,k,nodes);b,_=radial_pair(t,p,k,nodes);req(a==b,'signed radial symmetry')
 # exact elementary moment and directed log bound with rational ln2 series
 r=logratio(F(1),F(2));req(F('.6931471805599453094172321214581765680755')<of(r)[0]<of(r)[1]<F('.6931471805599453094172321214581765680756'),'log2 bracket')
 e=expneg(F(0));req(e==(E,E) and expneg(F(120))==(0,1),'exp bound')
 req(sign_split(2,-2,-1,3,0,4)==[F(0),F(1),F(2),F(4)],'signed split')
 gram_spd([[F(2),F(1)],[F(1),F(2)]])
 for fn in (lambda:gram_spd([[F(1),F(2)],[F(2),F(1)]]),lambda:logratio(1,3),lambda:expneg(-1),lambda:radial_pair([{2:F(1)}],[{2:F(1)}],True,[0,1]),lambda:integrate({-1:F(1)},0,1)):
  try:fn()
  except (ValueError,TypeError,ZeroDivisionError):pass
  else:raise ValueError('negative generic control accepted')
 # Frozen 64-cell unrelated integer profiles, actual symbolic key count and both orientations,
 # generic potential parameters; no actual target d or source donor radial products.
 nodes=[0];steps=[5,10,40,160]
 # ensure adjacent width<=left radius, use repeated step groups
 for i in range(64):nodes.append(nodes[-1]+steps[min(i//16,3)])
 q=[]
 for j in range(7):
  v=[0]+[((i+2)*(j+3)*100000003)%99999999999*(1 if (i+j)%11 else -1) for i in range(1,64)]+[0];q.append(v)
 pars=(F(2,3),F(4,5),F(7,8),F(2,9),F(-5,7),[[(F(3,4),F(2,3))],[(F(7,6),F(3,5))]])
 t0=time.time();bank=calc_bank(nodes,q,plan,pars,True);dt=time.time()-t0
 t1=time.time();op=calc_bank(nodes,q[:2],old_plan(plan),pars,True);dto=time.time()-t1
 # fixed 4x conservative extrapolation, include both orientations, all key banks,
 # exponential envelopes, mixed potential/centrifugal, old-parent replay and serialization/solve.
 estimate=time.time()-START+4*(dt+dto)*6200/64+120+60
 eb=len(json.dumps([bank[3],bank[4],op[3],op[4]],default=str).encode());eproj=scratch()+4*eb*6200/64+16*2**20
 write('COST.json',{'synthetic_seconds_all_keys':dt,'synthetic_seconds_old_parent':dto,'elapsed':time.time()-START,'forecast_seconds':estimate,'synthetic_chunk_bytes':eb,'forecast_evidence':eproj,'keys':{'G':len(plan[1]),'H':len(plan[2]),'R':len(plan[3]),'R_counts':dict(Counter(k[2] for k in plan[3]))},'admit':estimate<850 and eproj<112*2**20})
 write('CONTROLS.json',{'status':'PASS','angular_generic':True,'origin5':True,'signed_reverse5':True,'strict_negative_controls':5,'log2':of(r),'cost_admission':estimate<850 and eproj<112*2**20})
 write('KEY-PLAN.json',{'cells':[[i,j,[[k,v] for k,v in gg.items()],[[k,v] for k,v in hh.items()],[[k,v] for k,v in rr.items()]] for i,j,gg,hh,rr in plan[0]],'G':plan[1],'H':plan[2],'R':plan[3]})
 print('generic controls and cost forecast',dt,dto,estimate,eproj,flush=True)
def load_old():
 P=Path('inputs/sources')
 def ints(vals):
  req(len(vals)==6201,'profile length')
  out=[]
  for x in vals:
   if type(x)is int:y=x
   elif type(x)is str and str(int(x))==x:y=int(x)
   else:raise ValueError('profile integer')
   out.append(y)
  req(out[0]==0 and out[-1]==0 and normmax(out)>0,'profile endpoints')
  return out
 s=ints(json.load(open(P/'old-physical-s.json'))['q']);p=ints(json.load(open(P/'old-physical-p.json')))
 return [s,p],ints
def grid():
 n=[0]
 while n[-1]<160000:
  a=n[-1];n.append(min(160000,a+(5 if a<16000 else 10 if a<32000 else 40 if a<64000 else 160)))
 req(len(n)==6201 and 56000 in n,'frozen grid')
 return n
def execute():
 req(Path('PRELOCK.sha256').exists() and json.load(open('CONTROLS.json'))['status']=='PASS','prelock')
 if not json.load(open('COST.json'))['admit']:
  write('RESULT.json',{'status':'CAPACITY NONWIN','reason':'fixed resource forecast exceeded before target d/integrals','prelock':sha('PRELOCK.sha256')});return
 plan=angular.key_plan();nodes=grid();q,ints=load_old()
 # actual old-parent replay first, no new direction created yet
 GG,HH,RR,hh,rr=calc_bank(nodes,q,old_plan(plan),source_params(),True)
 G,H=form(old_plan(plan)[0],GG,HH,RR)
 old=scale(H[0][0],1/G[0][0]);oldLo,oldHi=of(old)
 req(oldHi<=F('-.703856130097'),'old parent upper compatibility')
 # independent archived onebody and exchange/source old upper checks (new valid lower not above old upper)
 s=of(scale(HH[0,0,0],1/GG[0,0]));p=of(scale(HH[1,1,1],1/GG[1,1]))
 UJ=of(scale(RR[(0,0),(1,1),0],1/(GG[0,0]*GG[1,1])))
 X=of(scale(RR[(0,1),(0,1),1],F(1,3)/(GG[0,0]*GG[1,1])))
 req(s[1]<=F('-.534462924102') and p[1]<=F('-.362547339381') and UJ[1]<=F('.240835824107') and X[0]>=F('.047681690721'),'old parent component control')
 write('OLD-PARENT.json',{'G':G[0][0],'H':of(H[0][0]),'E':of(old),'onebody_s':s,'onebody_p':p,'direct':UJ,'exchange':X,'onebody_rows':hh,'radial_rows':rr,'old_archived_U':F('-.703856130097')})
 print('OLD-PARENT replay sealed',sha('OLD-PARENT.json'),flush=True)
 P=Path('inputs/sources');t=json.load(open(P/'trials.json'));s0=ints(t['s']['q']);p1=ints(t['p']['q']);p2=ints(json.load(open(P/'p2.json'))['q']);s2=[]
 for part in json.load(open(P/'s2-parts.json')):s2+=json.load(open(P/f"s2-q-start-{part['start']:04d}.json"))
 s2=ints(s2)
 d=[round(F(x,U)*v/(1+F(x,5*U))) for x,v in zip(nodes,p1)];req(d[0]==d[-1]==0 and normmax(d)>0,'d integer shape')
 q+=[s0,s2,p1,p2,d];write('RADIAL-PROFILES.json',{'nodes':nodes,'raw_integer_profiles':q,'normmax':[normmax(v) for v in q],'order':['old-s','old-p','s0','s2','p1','p2','d']})
 GG,HH,RR,hh,rr=calc_bank(nodes,q,plan,source_params(),True)
 G,H=form(plan[0],GG,HH,RR);pivs=gram_spd(G)
 write('MATRIX.json',{'G':G,'H':[[of(x) for x in r] for r in H],'Gram_pivots':pivs,'onebody_rows':hh,'radial_rows':rr,'norm_rows':[[k,v] for k,v in GG.items()]})
 mp.mp.dps=80
 def mm(x):x=F(x);return mp.mpf(x.numerator)/x.denominator
 scales=[mp.sqrt(mm(G[i][i])) for i in range(6)];mG=mp.matrix([[mm(G[i][j])/(scales[i]*scales[j]) for j in range(6)] for i in range(6)]);mH=mp.matrix([[mm(F(H[i][j][0]+H[i][j][1],2*S))/(scales[i]*scales[j]) for j in range(6)] for i in range(6)])
 L=mp.cholesky(mG);Li=L**-1;B=Li*mH*Li.T;B=(B+B.T)/2
 vals,vecs=mp.eigsy(B);v=Li.T*vecs[:,0];v=[v[i]/scales[i] for i in range(6)]
 v=[x/max(map(abs,v)) for x in v]
 if next(x for x in v if x)<0:v=[-x for x in v]
 def roundmp(x):
  sg,ma,ex,bc=x._mpf_;z=F((-1 if sg else 1)*ma)*(F(2)**ex);return round(z*10**24)
 qi=[roundmp(x) for x in v];req(max(map(abs,qi))==10**24 and next(x for x in qi if x)>0,'q sign scale')
 write('PROPOSAL.json',{'q':qi,'denominator':10**24,'basis_source':sha('RADIAL-PROFILES.json'),'matrix_sha':sha('MATRIX.json'),'mpmath':mp.__version__,'raw':list(map(str,v))})
 Path('proposal-only').mkdir();write('proposal-only/Q.json',{'q':qi,'denominator':10**24,'radial_sha':sha('RADIAL-PROFILES.json'),'basis_order':'old sp,s0p1,s0p2,s2p1,s2p2,p1d'})
 # d profile is exact deterministic source-derived no physical outcome; peer receives only Q and this profile binding.
 write('proposal-only/RADIAL-PINS.json',{'source':sha('inputs/sources/official-source.json'),'design':sha('inputs/DESIGN.md'),'radial_sha':sha('RADIAL-PROFILES.json'),'d_hash':hashlib.sha256(json.dumps(d,separators=(',',':')).encode()).hexdigest()})
 Path('proposal-only/PROPOSAL.sha256').write_text(''.join(sha('proposal-only/'+n)+'  '+n+'\n' for n in ('Q.json','RADIAL-PINS.json')))
 Path('PROPOSAL-FREEZE.sha256').write_text(''.join(sha(n)+'  '+n+'\n' for n in ('MATRIX.json','RADIAL-PROFILES.json','PROPOSAL.json','OLD-PARENT.json','proposal-only/Q.json','proposal-only/RADIAL-PINS.json','proposal-only/PROPOSAL.sha256')))
 print('PROPOSAL FROZEN',sha('proposal-only/PROPOSAL.sha256'),flush=True)
 xy=[F(x,10**24) for x in qi];N=sum(xy[i]*xy[j]*G[i][j] for i in range(6) for j in range(6));req(N>0,'positive norm')
 energy=(0,0)
 for i in range(6):
  for j in range(6):energy=add(energy,scale(H[i][j],xy[i]*xy[j]))
 lo,hi=of(scale(energy,1/N));Uhi=F(ceil(hi*10**12),10**12);Llo=F(floor(lo*10**12),10**12)
 out={'status':'AUTHOR PASS' if Uhi<=F('-.711500') else 'CERTIFICATE NONWIN','trial_interval':[Llo,Uhi],'old_same_state_interval':[oldLo,oldHi],'old_archived_U':F('-.703856130097'),'incremental_gain_lower':oldLo-Uhi,'primary':Uhi<=F('-.711500'),'multiplicity':Uhi<F('-.710947'),'stretch':Uhi<=F('-.719500'),'first_spin':Uhi<F('-.719354'),'norm':N,'resources':{'wall':time.time()-START,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scratch':scratch()}}
 write('RESULT.json',out)
if __name__=='__main__':
 import sys
 req(os.sched_getaffinity(0)=={7},'affinity');req(resource.getrlimit(resource.RLIMIT_AS)[0]<=512*2**20,'AS cap')
 if sys.argv[1]=='control':controls()
 elif sys.argv[1]=='target':execute()
 else:raise ValueError('mode')
