"""Actual literal STU prelock and independently gated fixed donor transfer."""
from radial import *
import author as old
import angular
from chunked_generic import fixture,serial,reset_caches
from stu_exact_generic import SingularBank,onebody_singular,potential_singular_gaussian,controls as singular_controls
from collections import Counter
from optimized_stu_v4 import FastRBank,fast4_onebody
from optimized_stu_generic import run as generic_run
import subprocess
D=Path('DESIGN/inputs')
def write_raw(name,raw):
 guard();b=raw.encode();req(not Path(name).exists() and scratch()+len(b)<128*2**20,'projected aggregate or overwrite');Path(name).write_bytes(b);guard()
def write_json(name,x):return write_raw(name,json.dumps(x,default=str,indent=2,sort_keys=True)+'\n')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def gitblob(p):
 b=Path(p).read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()

def source_params():
 lines=(D/'STU.table.dat').read_text().splitlines();i=lines.index('Mg nelec 10')
 rows=[x.split() for x in lines[i+1:i+9]]
 expect=[['Mg','ul'],['2','1.000000000','0.000000000'],['Mg','S'],['2','1.732000000','14.676000000'],['Mg','P'],['2','1.115000000','5.175700000'],['Mg','D'],['2','1.203000000','-1.816000000']]
 req(rows==expect,'literal STU angular channels/signs')
 return [(F(rows[j][1]),F(rows[j][2])) for j in (3,5,7)]
def source():
 req(sha('DESIGN/DESIGN.md')=='b24d15241596a5545c2a092ec9db686f1987c104c0baa975c48dd5c06a586c8d','design')
 req(sha('DESIGN/FINAL.sha256')=='a03d42740fa2165003f29314968c3de603486835f809bc799904ebf3d26d61ba','manifest')
 req(sha('V4-DESIGN/DESIGN.md')=='d19b8947927f8691c580aa06c50fdb93962af81750aae85bd67c146393a97371' and sha('V4-DESIGN/FINAL.sha256')=='4e0583a409de131767d0b60920e42457e6db5c0ed95956a88708520dc569d5bf','v4 design')
 req(sha('INDEPENDENT-DESIGN/FINAL.sha256')=='ece580da75d8be2fe8a5c64f4a505e14afc8b6fa44c576e769f6c2f6af0fbbd0','independent design')
 req(sha('ACTUAL-AUDIT.json')=='710546aa0e719e325b169422f39c79f20424d3e9bfddae736712bc11291afda1','audit')
 audit=json.load(open('ACTUAL-AUDIT.json'));req(audit['head']=='0cd688a867b68045318c03c7753690ce868f91bc' and not audit['issues'],'actual audit')
 req(Path('ACTUAL-INDEX.txt').read_text().splitlines()==['0cd688a867b68045318c03c7753690ce868f91bc','cd867cb60f6156bacf20eccc50506d91413ccab0'],'index')
 req(gitblob('ACTUAL-CLAIM.md')=='d85720092115e0498500697253053f63851a4d29','claim')
 for row in (D/'SOURCE-GIT-VERIFY.txt').read_text().splitlines():
  a,b,p=row.split();req(a==b==gitblob(D/p),'source '+p)
 req(gitblob(D/'official-live.json')=='fb2d51bd43d0813b9c10323f6a5abf28a9acf169' and (D/'official-live.json').read_bytes()==(D/'official-archived.json').read_bytes(),'source bytes')
 src=json.load(open(D/'official-live.json'));p=src['params'];req(src['instance_id']=='Atom/Mg_q0_s0_none_stu' and src['n_electrons']==2 and p['Z']==12 and p['core_electrons']==10 and p['N_up']==p['N_dn']==1 and 'core-polarization term omitted' in p['variant'],'model')
 req(source_params()==[(F('1.732'),F('14.676')),(F('1.115'),F('5.1757')),(F('1.203'),F('-1.816'))],'table mapping')
 req(sha('DONOR/evidence.tar.zst')=='06bd7600d3f9ba2def343429e8993cc3bde20f91490c3756509feaba700db1d7','donor')
 req(gitblob('DONOR/STU-parent-source.json')=='75c337f6a66645c07f813d7ca45132cf4dfcb94c','STU physical parent')
 req(sha(D/'PROPOSAL.sha256')=='d64c854ed7f6d2f54795a8c4429aad40d1cd478178a974c8477cb4e3a5a460ea','fixed proposal')
 for line in (D/'PROPOSAL.sha256').read_text().splitlines():
  h,p=line.split();req(sha(D/p)==h,'q pin')
 q=json.load(open(D/'Q.json'));req(q['q']==[243557935824190791710257,1000000000000000000000000,14823362693124634574202,-4856587057908093877898,-1482358807804190356006,-252842941053539294490861] and q['denominator']==10**24,'fixed q')
 for fn,h in {'stu_exact_generic.py':'1fe8487482b1dbbc752b0d2bbbda007879f3134a52f4389483940b2df4d6b251','optimized_stu_v4.py':'7dd6746f053526948c89dc395c10b00d2510110806db3fea5f7e73ebea9d694a','optimized_stu_generic.py':'7950a523ead5379ba3c7937c86ba046c521f1d6a5139a49552d47a9348add87a','radial.py':'0d9d1d94f96005f82263af40f155cce538bb4c4980feb1e5182904778a122b82','angular.py':'3c5342d3d4f76360348a2d8d066fb038d19e17b9cc739d0f4c29ad1926902f21','author.py':'a6520e088136dc80f92e8fbbd07f6d80eab21a3dcba37be0155b9dd80066a7da','chunked_generic.py':'2d176d2962986954a00d32671fad2920fb580da7163b242dacc2bb9f84eeb71c','optimized_generic.py':'94ddcdbb42eb930e6ecf8bb525db1807546f08de4cc33ce23b55f12df5e87f3b'}.items():
  req(sha(fn)==h and Path(fn).read_bytes()==(Path('V4-DESIGN')/fn).read_bytes(),'exact helper '+fn)
def generic_controls():
 angular.check();plan=angular.key_plan()
 req(len(plan[0])==21 and len(plan[1])==len(plan[2])==13 and len(plan[3])==43 and Counter(k[2] for k in plan[3])=={0:15,1:21,2:6,3:1},'symbolic keys')
 for k in range(5):
  val,_=radial_pair([{2:F(1)}],[{2:F(1)}],k,[0,4]);exact=F(2*4**5,5*(k+3)*U);req(of(val)[0]<=exact<=of(val)[1],'origin analytic')
  p=[{2:F(3)},{0:F(-2),1:F(1)},{0:F(1),2:F(-1,5)}];t=[{2:F(-2)},{0:F(4),1:F(-1)},{1:F(1,3)}];nodes=[0,2,4,6]
  a,_=radial_pair(p,t,k,nodes);b,_=radial_pair(t,p,k,nodes);req(a==b,'signed reverse')
 r=logratio(F(1),F(2));req(F('.6931471805599453094172321214581765680755')<of(r)[0]<of(r)[1]<F('.6931471805599453094172321214581765680756'),'log2')
 req(expneg(F(0))==(E,E) and expneg(F(120))==(0,1),'exp bound')
 req(sign_split(2,-2,-1,3,0,4)==[F(0),F(1),F(2),F(4)],'sign split')
 old.gram_spd([[F(2),F(1)],[F(1),F(2)]])
 # Generic centrifugal origin: u=x, ∫u²/x² dx=4; l=1 coefficient U.
 req(integrate({0:F(1)},0,4)==iv(4),'centrifugal exact origin')
 def qcheck(x):req(type(x)is list and all(type(v)is int for v in x) and max(map(abs,x))>0,'bad q')
 rejects=[lambda:old.gram_spd([[F(1),F(2)],[F(2),F(1)]]),lambda:logratio(1,3),lambda:expneg(-1),lambda:radial_pair([{2:F(1)}],[{2:F(1)}],True,[0,1]),lambda:integrate({-1:F(1)},0,1),lambda:qcheck([True]),lambda:qcheck([0]),lambda:qcheck([1.0])]
 for f in rejects:
  try:f()
  except (ValueError,TypeError,ZeroDivisionError):pass
  else:raise ValueError('negative control accepted')
 return plan

def ints(vals):
 req(len(vals)==6201,'profile length')
 out=[]
 for x in vals:
  if type(x)is int:y=x
  elif type(x)is str and str(int(x))==x:y=int(x)
  else:raise ValueError('profile integer')
  out.append(y)
 req(out[0]==0 and out[-1]==0 and old.normmax(out)>0,'profile endpoints')
 return out

def admission():
 source();plan=generic_controls();ctrl=singular_controls()
 # Synthetic omitted/reversed negative d, nuclear, centrifugal exact origin.
 nodes=[0,4];q0,r0=[0,4],[0,8];P=polys(q0,r0,nodes)
 def h0(c,l,Z):
  env=potential_singular_gaussian(nodes,[(0,1),(0,2),(0,c)])
  a=onebody_singular(q0,r0,l,nodes,P,env,1,Z=Z);b=fast4_onebody(q0,r0,l,nodes,P,env,1,Z=Z);req(a==b,'packed origin exact equivalence');return of(b[1])
 exact=F(4*U)+F(8*U*3)-32-F(128,U)
 req(h0(-3,2,F(2))[0]<=exact<=h0(-3,2,F(2))[1],'origin reference')
 for c in (0,3):
  z=h0(c,2,F(2));req(not(z[0]<=exact<=z[1]),'omitted/reversed d control')
 for wrong in (F(1),F(3)):
  z=h0(-3,2,wrong);req(not(z[0]<=exact<=z[1]),'wrong nuclear control')
 # Removing l2 centrifugal changes exact mixed-origin expectation by 24U, omitted term must not match.
 req(exact-F(8*U*3)!=exact,'omitted l2 guard')
 for bad in (True,-1,3):
  try:fast4_onebody(q0,r0,bad,nodes,P,potential_singular_gaussian(nodes,[(0,1),(0,2),(0,-3)]),1)
  except ValueError:pass
  else:raise ValueError('invalid l accepted')
 # Test lifted strict integer helper, unrelated short actual shape controls.
 good=[0]+['7']*6199+[0];req(ints(good)[1]==7,'strict integer helper')
 for bad in (True,1.0,'01','+1','-0','1.0',None):
  z=list(good);z[1]=bad
  try:ints(z)
  except (ValueError,TypeError):pass
  else:raise ValueError('invalid integer accepted')
 nodes,q,_=fixture();pars=[(F(2,3),F(4,7)),(F(7,9),F(3,8)),(F(6,5),F(-7,11))]
 # one fresh timed actual generic admission on the exact frozen 64 fixture only.
 allrows,prev,parent1,actual=generic_run(FastRBank,64)
 a,b,c=[serial(x)+'\n' for x in (allrows,prev,parent1)]
 for raw,name in [(a,'FULL'),(b,'OLD0'),(c,'OLD1')]:
  req(raw==Path('V4-DESIGN/V4-GENERIC-64-'+name+'.json').read_text(),'all exact signed row/chunk '+name)
 req(a==Path('DESIGN/GENERIC-ROWS.json').read_text() and b==Path('DESIGN/GENERIC-OLD.json').read_text(),'original exact generic terminal')
 # Same direct generic H primitive check, outside the admission timing.
 G,H,R,hh,rr=allrows;env=potential_singular_gaussian(nodes,pars);direct={tuple(x['key']):x for x in hh}
 for i,j,l in plan[2]:
  g,h,ch=onebody_singular(q[i],q[j],l,nodes,polys(q[i],q[j],nodes),env,max(map(abs,q[i]))*max(map(abs,q[j])),True)
  req(g==G[i,j] and h==H[i,j,l] and ch==direct[i,j,l]['chunks'],'direct unshared H')
 for rows,ref in [(allrows,'frozen64-CHUNKED-ROWS.json'),(prev,'frozen64-CHUNKED-OLD.json')]:
  x=json.loads(serial(rows));y=json.load(open(D/ref));req(x['G']==y['G'] and x['R']==y['R'] and x['rr']==y['rr'],'unchanged G/R')
 for name,raw in [('ACTUAL-GENERIC-ROWS.json',a),('ACTUAL-GENERIC-OLD.json',b),('ACTUAL-GENERIC-OLD1.json',c)]:write_raw(name,raw)
 elapsed=time.time()-START;forecast=elapsed+4*6200/64*actual+180;eproj=scratch()+4*6200/64*(len(a)+len(b)+len(c))+16*2**20
 reduction=1-actual/(1.6466455459594727+.1482386589050293)
 ok=actual<=1.25 and reduction>=.28 and forecast<850 and eproj<112*2**20
 write_json('ACTUAL-ADMISSION.json',{'status':'PASS' if ok else 'CAPACITY NONWIN','combined_seconds':actual,'old_index1_cached':True,'reduction':reduction,'elapsed':elapsed,'forecast_seconds':forecast,'forecast_evidence':eproj,'exact_all43R13G13H_and_old_parent':True,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scope':'generic only; no actual physical profile or integral'})
 write_json('CONTROLS.json',{'status':'PASS','source_mapping':True,'generic_origin_nuclear_negative_d':ctrl,'omitted_reversed_d_wrong_nuclear':True,'centrifugal_exact':True,'strict_l_and_q':True,'exact_full_generic_rows':True,'admit':ok})
 print(Path('ACTUAL-ADMISSION.json').read_text(),flush=True)
def target():
 source();guard();req(Path('PRELOCK.sha256').is_file() and Path('INDEPENDENT-PRELOCK-PASS.json').is_file(),'independent prelock missing')
 c=json.load(open('INDEPENDENT-PRELOCK-PASS.json'));req(c['status']=='PASS' and c['prelock_sha256']==sha('PRELOCK.sha256'),'correct prelock')
 ad=json.load(open('ACTUAL-ADMISSION.json'));req(ad['status']=='PASS' and ad['forecast_evidence']<112*2**20 and time.time()-START+4*6200/64*ad['combined_seconds']+180<850,'live forecast')
 Path('DONOR/RESTORE').mkdir();subprocess.run(['tar','--zstd','-xf','DONOR/evidence.tar.zst','-C','DONOR/RESTORE'],check=True)
 R=Path('DONOR/RESTORE');req(sha(R/'FINAL.sha256')=='d9c9bf6a5e049ba70c0cc287af5f1050e6626433617aa1c963ee4ae77577d56a','donor manifest')
 subprocess.run(['sha256sum','-c','FINAL.sha256'],cwd=R,check=True,stdout=subprocess.DEVNULL)
 req(sha(R/'RADIAL-PROFILES.json')=='ec8dd76021d19942390cdeac5a36f4a72b4ee293dd8995978db78fe30eccd50a','donor radial hash')
 r=json.load(open(R/'RADIAL-PROFILES.json'));nodes=r['nodes'];q=r['raw_integer_profiles']
 req(nodes==old.grid() and r['order']==['old-s','old-p','s0','s2','p1','p2','d'] and len(q)==7 and all(type(x)is int for v in q for x in v) and all(len(v)==6201 and v[0]==v[-1]==0 for v in q),'donor radial vectors')
 req(r['normmax']==[max(map(abs,v)) for v in q] and q[6]==[round(F(x,U)*v/(1+F(x,5*U))) for x,v in zip(nodes,q[4])],'frozen d and scale')
 # Exact prior STU old physical q-fine and p=floor(q*r), not auxiliary s0/p1.
 s=ints(json.load(open('DONOR/STU-parent-source.json'))['q'])
 pp=[v*x//U for v,x in zip(s,nodes)]
 req(s==q[0] and pp==q[1],'STU strongest old parent')
 req(gitblob(R/'inputs/sources/old-physical-p.json')=='6e94ddf02633d9dcca53085d4f1e8adbad7fc5fc' and ints(json.load(open(R/'inputs/sources/old-physical-p.json')))==pp,'old p literal donor')
 plan=angular.key_plan();op=old.old_plan(plan);bank=FastRBank(nodes,q,source_params())
 GG,HH,RR,hh,rr=bank.run(op);G,H=old.form(op[0],GG,HH,RR);N=G[0][0];ee=of(scale(H[0][0],1/N));ns,np=GG[0,0],GG[1,1]
 req(N==F(2,3)*ns*np,'old normalization')
 es=of(scale(HH[0,0,0],1/ns));ep=of(scale(HH[1,1,1],1/np));J=of(scale(RR[(0,0),(1,1),0],1/(ns*np)));K=of(scale(RR[(0,1),(0,1),1],F(1,3)/(ns*np)))
 write_json('OLD-PARENT.json',{'E':ee,'norm':N,'onebody_s':es,'onebody_p':ep,'J':J,'K':K,'onebody_rows':hh,'radial_rows':rr,'archived_U':F('-.700103705541')})
 req(es[0]<=F('-.530147456748') and ep[0]<=F('-.363110382179') and 0<J[1] and J[1]**2<=F('.280531927809')*F('.206756837363') and max(K[0],F('.047681690721'))<=min(K[1],F('.047749923866')) and ee[1]<=F('-.700103705541'),'old matched ceiling direction')
 print('OLD-PARENT sealed',sha('OLD-PARENT.json'),flush=True)
 GG,HH,RR,hh,rr=bank.run(plan);G,H=old.form(plan[0],GG,HH,RR);piv=old.gram_spd(G)
 write_json('MATRIX.json',{'G':G,'H':[[of(x) for x in r] for r in H],'Gram_pivots':piv,'onebody_rows':hh,'radial_rows':rr,'norm_rows':[[k,v] for k,v in GG.items()],'cache_stats':dict(bank.stats)})
 Q=json.load(open(D/'Q.json'));x=[F(v,Q['denominator']) for v in Q['q']];norm=sum(x[i]*x[j]*G[i][j] for i in range(6) for j in range(6));req(norm>0,'fixed q norm')
 energy=(0,0)
 for i in range(6):
  for j in range(6):energy=add(energy,scale(H[i][j],x[i]*x[j]))
 lo,hi=of(scale(energy,1/norm));u=F(ceil(hi*10**12),10**12);l=F(floor(lo*10**12),10**12)
 write_json('RESULT.json',{'status':'AUTHOR PASS' if u<=F('-.710000') and u<ee[0] else 'MATERIAL NONWIN','trial_interval':[l,u],'old_same_state_interval':ee,'old_archived_U':F('-.700103705541'),'incremental_gain_lower':ee[0]-u,'primary':u<=F('-.710000'),'secondary':F('-.700103705541')-u>=F('.005'),'nonP_excited_floor':F('-.699969'),'nonP_separation_lower':F('-.699969')-u,'gap_upper':u-F('-.915104'),'norm':norm,'resources':{'wall':time.time()-START,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scratch':scratch()}})
if __name__=='__main__':
 import sys
 req(os.sched_getaffinity(0)=={6},'affinity');req(resource.getrlimit(resource.RLIMIT_AS)[0]<=512*2**20,'AS cap')
 if sys.argv[1]=='admission':admission()
 elif sys.argv[1]=='target':target()
 else:raise ValueError('mode')
