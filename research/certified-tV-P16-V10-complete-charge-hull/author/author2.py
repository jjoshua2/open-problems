from kernels import *
import numpy as np
import math
SCALE=10**9
QSCALE=10**12
def num_frac(v):
 f=float(v);req(math.isfinite(f),'nonfinite proposal');return F(*f.as_integer_ratio())
def floor_cut(v):return (num_frac(v)*SCALE).__floor__()-10
def quant(v):return round(num_frac(v)*QSCALE)
def matrix_scaled(A,G,n):return [[sub(sc(v,SCALE),(n*G[i],0) if i==j else (0,0)) for j,v in enumerate(row)] for i,row in enumerate(A)]
def form(A,G,q):
 n=sum(m*(v[0]**2+v[1]**2) for m,v in zip(G,q));h=(0,0)
 for i,row in enumerate(A):
  for j,a in enumerate(row):h=add(h,mul(conj(q[i]),mul(a,q[j])))
 req(n>0 and not h[1],'weighted norm/action');return n,h[0]
def numeric(A,G):
 n=len(G);B=np.zeros((n,n),dtype=np.complex128)
 for i in range(n):
  for j in range(i,n):
   val=complex(*A[i][j])/(math.sqrt(G[i])*math.sqrt(G[j]));B[i,j]=val;B[j,i]=val.conjugate()
 req(np.isfinite(B).all() and np.array_equal(B,B.conj().T),'proposal Hermitian')
 ws,vs=np.linalg.eigh(B);val=float(ws[0]);v=vs[:,0]
 req(np.isfinite(v).all() and math.isfinite(val),'nonfinite eig')
 raw=np.array([v[i]/math.sqrt(G[i]) for i in range(n)],dtype=np.complex128)
 pivot=max(range(n),key=lambda i:(abs(raw[i]),-i));z=raw[pivot];amp=abs(z);req(amp>0 and math.isfinite(amp),'zero numerical pivot')
 scaled=raw*(z.conjugate()/amp)/amp;q=[(quant(c.real),quant(c.imag)) for c in scaled]
 req(len(q)==n and all(type(a)is int and type(b)is int and max(abs(a),abs(b))<=QSCALE for a,b in q),'q shape/range')
 req(q[pivot]==(QSCALE,0) and any(v!=(0,0) for v in q),'q pivot')
 return {'lambda_hex':val.hex(),'eigenvector_hex':[[float(c.real).hex(),float(c.imag).hex()] for c in v],'raw_hex':[[float(c.real).hex(),float(c.imag).hex()] for c in raw],'pivot':pivot,'q':q,'L_num':floor_cut(val),'L_den':SCALE,'q_scale':QSCALE}
def orientation(E,i,j,k):return ((k-i)*E[j][0]-(k-j)*E[i][1]-(j-i)*E[k][1],(k-i)*E[j][1]-(k-j)*E[i][0]-(j-i)*E[k][0])
def slope(E,i,j):return ((E[j][0]-E[i][1])/(j-i),(E[j][1]-E[i][0])/(j-i))
def hull(E):
 chain=[];trace=[]
 for k in sorted(E):
  while len(chain)>=2:
   i,j=chain[-2:];a,b=orientation(E,i,j,k)
   if a>0:trace.append([i,j,k,a,b,'pop']);chain.pop()
   elif b<0:trace.append([i,j,k,a,b,'keep']);break
   else:return {'pass':False,'reason':'unknown/collinear orientation','tested':trace+[[i,j,k,a,b,'unresolved']]}
  chain.append(k)
 omitted=[]
 for j in sorted(set(E)-set(chain)):
  i=max(x for x in chain if x<j);k=min(x for x in chain if x>j);a,b=orientation(E,i,j,k)
  if a<=0:return {'pass':False,'reason':'omitted chord nonstrict','tested':trace,'tentative':chain}
  omitted.append([i,j,k,a,b])
 slopes=[(i,j,*slope(E,i,j)) for i,j in zip(chain[:-1],chain[1:])]
 if any(a[3]>=b[2] for a,b in zip(slopes[:-1],slopes[1:])):return {'pass':False,'reason':'slope order unresolved','tested':trace,'tentative':chain}
 return {'pass':True,'retained':chain,'tested':trace,'omitted_chords':omitted,'slopes':slopes}
def control2():
 req(os.sched_getaffinity(0)=={7},'CPU affinity')
 req(resource.getrlimit(resource.RLIMIT_AS)[0]<=512*2**20,'AS cap')
 source=json.load(open('inputs/sources/source.json'))
 req(source['model']=='tV' and source['lattice']=='square' and source['n_sites']==16 and source['boundary']=='P' and source['params']=={'Nf':5,'V':10} and source['instance_id']=='tV/square_16_P_5_10','source mismatch')
 req(sha('inputs/DESIGN.md')=='d954001500fe7e39425c31f88e6935d96b94372f10638923f0312f48faf1ef86','design mismatch')
 req(sha('inputs/post-audit.json')=='856b84ed27eba4669220632c85d7bf8cac6904e52bbfd7cf96bbcf404cbf934d','audit mismatch')
 req(sha('inputs/independent-review/FINAL.sha256')=='83bab588ba81b6cecdff6fee73acd6b9fa8df7a23568ccb8ab6d7f5852457e83','review mismatch')
 energies,accepted=ring_control()
 q=(1<<0)|(1<<2);other=(1<<0)|(1<<1)
 req(len({trans(q,p)[0] for p in ring_perms()})==2 and len({trans(other,p)[0] for p in ring_perms()})==4,'generic weighted gram')
 A=[[(5,0),(1,2)],[(1,-2),(7,0)]];G=[2,4];prop=numeric(A,G);q=[tuple(x) for x in prop['q']]
 fact=bareiss(matrix_scaled(A,G,prop['L_num']));req(fact['pass'],'weighted generic PD')
 n,h=form(A,G,q);req(F(h,n)>F(prop['L_num'],SCALE),'weighted generic Rayleigh')
 req(floor_cut(-1.0)==-1000000010 and floor_cut(1.0)==999999990,'cut exact')
 req(round(F(1,2))==0 and round(F(3,2))==2 and round(F(-1,2))==0 and round(F(-3,2))==-2,'ties even')
 req(round(num_frac(.5))==0 and round(num_frac(-1.5))==-2,'binary ties')
 positive=bareiss([[(3,0),(1,1)],[(1,-1),(2,0)]]);indef=bareiss([[(1,0),(0,2)],[(0,-2),(1,0)]]);zero=bareiss([[(0,0)]])
 req(positive['pass'] and not indef['pass'] and not zero['pass'],'generic exact pivots')
 C={0:(F(0),F(0)),1:(F(-2),F(-2)),2:(F(0),F(0)),3:(F(-1),F(-1))};H=hull(C);req(H['pass'] and H['retained']==[0,1,3],'generic strict hull')
 C={0:(F(0),F(0)),1:(F(1),F(1)),2:(F(2),F(2))};req(not hull(C)['pass'],'collinear hull rejection')
 def verify_q(q,n):req(len(q)==n and all(type(z)is tuple and len(z)==2 and all(type(x)is int for x in z) for z in q) and any(z!=(0,0) for z in q),'invalid q')
 def gram(g):req(type(g)is int and g in (2,4),'bad synthetic Gram')
 def stabilizer(s):req(s==-1,'wrong stabilizer')
 def completeness(x):req(sum(x)==6,'wrong dimension')
 def ph_identity(N,shift):req(shift==40*(8-N),'PH shift')
 def badcar():
  z,s=car(0b0101,3,0);req(-s==car(z,0,3)[1],'inverted CAR')
 rejects=[lambda:verify_q([(True,0)],1),lambda:verify_q([(0.,0)],1),lambda:verify_q([(0,0)],1),lambda:verify_q([(1,0)],2),lambda:gram(3),lambda:gram(True),lambda:stabilizer(1),lambda:completeness([2,3]),lambda:bareiss([[(1,1)]]),lambda:div((1,0),2),lambda:edges_validate([(0,1),(0,1)],4),lambda:badcar(),lambda:ph_identity(3,199)]
 for f in rejects:
  try:f()
  except (ValueError,TypeError):pass
  else:raise ValueError('malformed control passed')
 write('CONTROLS.json',{'status':'PASS','numpy':np.__version__,'ring_energies':energies,'ring_N2_accepted':accepted,'weighted_generic_PD_pivots':fact['pivots'],'weighted_generic_rayleigh':F(h,n),'generic_hull':H,'strict_negatives':len(rejects)+1,'scope':'generic only; no target construction'})
def construct(N):
 E=sorted({tuple(sorted((4*x+y,4*((x+1)%4)+y))) for x,y in product(range(4),repeat=2)}|{tuple(sorted((4*x+y,4*x+(y+1)%4))) for x,y in product(range(4),repeat=2)})
 req(len(E)==32,'target edges');seams=[(i,j) for i,j in E if abs(i//4-j//4)==3 or abs(i%4-j%4)==3];req(len(seams)==8,'seams')
 masks,H,ev,hopcnt,hoplog,diags=graph_h(16,N,E,10)
 expected=(120,32,896,14336,30720,9) if N==2 else (560,448,5824,93184,143360,35)
 req((len(masks),ev,hopcnt)==expected[:3],'physical counts')
 gs=list(product(range(4),repeat=2));perms=[tuple(4*((a//4+dx)%4)+(a%4+dy)%4 for a in range(16)) for dx,dy in gs]
 tc,cov=covariance(masks,H,perms);req(cov==expected[3],'covariance count');gidx={g:i for i,g in enumerate(gs)};comp=0
 for m in masks:
  for g,(z,s) in zip(gs,tc[m]):
   for h,(zz,ss) in zip(gs,tc[z]):
    gh=((g[0]+h[0])%4,(g[1]+h[1])%4);req(tc[m][gidx[gh]]==(zz,s*ss),'signed group composition');comp+=1
 req(comp==expected[4],'composition count')
 reps=[];omap={};supports=[];stabs=[]
 for m in masks:
  if m in omap:continue
  r=len(reps);reps.append(m);req(m==min(z for z,s in tc[m]),'canonical representative')
  local={}
  for g,(z,s) in zip(gs,tc[m]):
   if z not in local:local[z]=(g,s)
  st=[(g,s) for g,(z,s) in zip(gs,tc[m]) if z==m]
  req(len(local)*len(st)==16 and len(local) in (8,16),'orbit-stabilizer')
  if len(st)==2:req(N==2 and st[0]==((0,0),1) and st[1][1]==-1 and st[1][0] in ((2,0),(0,2),(2,2)),'short signed stabilizer')
  else:req(st==[((0,0),1)],'free stabilizer')
  for z,(g,s) in local.items():req(z not in omap,'orbit overlap');omap[z]=(r,g,s)
  supports.append(local);stabs.append(st)
 req(len(reps)==expected[5] and len(omap)==len(masks),'orbit coverage');req(sum(len(s)==8 for s in supports)==(3 if N==2 else 0),'short orbit count')
 write(f'PHYSICAL-N{N}.json',{'N':N,'masks':masks,'edges':E,'seams':seams,'hops':hoplog,'diagonals':diags,'translations':[{'mask':m,'mapped':tc[m]} for m in masks],'perms':perms,'gs':gs,'reps':reps,'stabilizers':stabs,'orbit_map':[[m,*omap[m]] for m in masks],'counts':{'masks':len(masks),'hops':hopcnt,'occupied_events':ev,'covariance':cov,'group_composition':comp,'orbits':len(reps)}})
 blocks=[];bases=[];ampmaps=[]
 for k in gs:
  kx,ky=k;allowed=[];am=[]
  for r,m in enumerate(reps):
   good=all(phase(kx*g[0]+ky*g[1])==(s,0) for g,s in stabs[r]);coeffs=defaultdict(lambda:(0,0))
   for g,(z,s) in zip(gs,tc[m]):coeffs[z]=add(coeffs[z],sc(phase(-kx*g[0]-ky*g[1]),s))
   if not good:req(all(v==(0,0) for v in coeffs.values()),'obstructed orbit nonzero');continue
   local={}
   for z,(g,s) in supports[r].items():
    coef=sc(phase(-kx*g[0]-ky*g[1]),s);req(coeffs[z]==sc(coef,len(stabs[r])),'coset phase consistency');local[z]=coef
   allowed.append(r);am.append(local)
  n=len(allowed);req(n==(6 if not(kx%2 or ky%2) else 8) if N==2 else n==35,'character dimension')
  G=[len(supports[r]) for r in allowed];mapidx={r:i for i,r in enumerate(allowed)}
  A=[[(0,0) for _ in range(n)] for _ in range(n)]
  for j,s in enumerate(allowed):
   m=reps[s]
   for z,v in H[m].items():
    r,(dx,dy),sgn=omap[z]
    if r not in mapidx:continue
    i=mapidx[r];A[i][j]=add(A[i][j],sc(phase(kx*dx+ky*dy),sgn*v*G[j]))
  herm(A);bases.append({'N':N,'k':list(k),'reps':[reps[r] for r in allowed],'G':G});blocks.append({'N':N,'k':list(k),'A':A,'G':G});ampmaps.append(am)
 req(sum(len(b['G']) for b in bases)==len(masks),'complete total dimension')
 for i,bi in enumerate(bases):
  for j,bj in enumerate(bases):
   mapj={r:l for l,r in enumerate(bj['reps'])}
   for l,r in enumerate(bi['reps']):
    if r not in mapj:continue
    other=ampmaps[j][mapj[r]];v=(0,0)
    for z,x in ampmaps[i][l].items():v=add(v,mul(conj(x),other[z]))
    req(v==((bi['G'][l],0) if i==j else (0,0)),'weighted character orthogonality')
 print('physical N',N,'PASS',len(masks),hopcnt,cov,comp,flush=True)
 return masks,H,bases,blocks,ampmaps
def propose():
 req(Path('PRELOCK.sha256').exists() and json.load(open('CONTROLS.json'))['status']=='PASS','prelock/controls')
 data={};allbases=[];allblocks=[];props=[]
 for N in (2,3):
  guard();masks,H,bases,blocks,amps=construct(N);data[N]=(masks,H,bases,blocks,amps);allbases+=bases;allblocks+=blocks
  for b in blocks:
   guard();p=numeric(b['A'],b['G']);props.append({'N':N,'k':b['k'],**p});print('proposal',N,b['k'],flush=True)
 req(len(props)==len(allbases)==len(allblocks)==32,'all proposals')
 write('BASIS.json',{'source_blob':'d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c','order':'N2 then N3, lex kx,ky, increasing representative masks','blocks':allbases})
 write('MATRICES.json',allblocks);write('PROPOSALS.json',{'basis_sha256':sha('BASIS.json'),'scale_L':SCALE,'scale_q':QSCALE,'blocks':props})
 Path('proposal-only').mkdir();write('proposal-only/BASIS.json',json.load(open('BASIS.json')))
 write('proposal-only/LQ.json',{'basis_sha256':sha('proposal-only/BASIS.json'),'scale_L':SCALE,'scale_q':QSCALE,'blocks':[{'N':p['N'],'k':p['k'],'L_num':p['L_num'],'L_den':p['L_den'],'q':p['q'],'q_scale':p['q_scale'],'pivot':p['pivot']} for p in props]})
 Path('proposal-only/PROPOSAL.sha256').write_text(''.join(sha('proposal-only/'+n)+'  '+n+'\n' for n in ('BASIS.json','LQ.json')))
 Path('PROPOSAL-FREEZE.sha256').write_text(''.join(sha(n)+'  '+n+'\n' for n in ('BASIS.json','MATRICES.json','PROPOSALS.json','PHYSICAL-N2.json','PHYSICAL-N3.json','proposal-only/BASIS.json','proposal-only/LQ.json','proposal-only/PROPOSAL.sha256')))
 print('PROPOSALS FROZEN',sha('proposal-only/PROPOSAL.sha256'),flush=True)
 return data,props
def exact(data,props):
 factors=[];rows=[];byN=defaultdict(list)
 for N in (2,3):
  masks,H,bases,blocks,amps=data[N];ps=[p for p in props if p['N']==N];req(len(ps)==16,'proposal count')
  for b,p,am in zip(blocks,ps,amps):
   guard();req(b['k']==p['k'],'proposal ordering');q=[tuple(z) for z in p['q']];L=F(p['L_num'],SCALE)
   req(len(q)==len(b['G']) and p['L_den']==SCALE and p['q_scale']==QSCALE and q[p['pivot']]==(QSCALE,0),'frozen q')
   M=matrix_scaled(b['A'],b['G'],p['L_num']);f=bareiss(M);factors.append({'N':N,'k':p['k'],'shifted_M':M,**f});write('MINORS.json',factors)
   if not f['pass']:
    write('RESULT.json',{'status':'CERTIFICATE NONWIN','reason':'strict PD failure','N':N,'k':p['k'],'prior_unchanged':True,'completed_blocks':len(factors)});return
   n,h=form(b['A'],b['G'],q);expanded={m:(0,0) for m in masks}
   for c,local in zip(q,am):
    for z,v in local.items():req(expanded[z]==(0,0),'overlapping expansion');expanded[z]=mul(c,v)
   hn={m:(0,0) for m in masks}
   for m,row in H.items():
    for z,v in row.items():hn[z]=add(hn[z],sc(expanded[m],v))
   nn=sum(a*a+b*b for a,b in expanded.values());hh=(0,0)
   for m in masks:hh=add(hh,mul(conj(expanded[m]),hn[m]))
   req(nn==n and hh==(h,0),'literal Rayleigh mismatch');U=F(h,n);req(L<U,'nonempty strict bracket')
   rows.append({'N':N,'k':p['k'],'Nnorm':n,'h':h,'L':L,'U':U,'full_q_Hq':[[m,expanded[m],hn[m]] for m in masks]});byN[N].append((L,U));write('RAYLEIGH.json',rows)
   print('exact pass',N,p['k'],'pivots',len(f['pivots']),flush=True)
 req(len(factors)==32 and sum(len(x['pivots']) for x in factors)==680,'all exact PD')
 en={N:(max(F(-6) if N==2 else F(-181,25),min(v[0] for v in byN[N])),min(v[1] for v in byN[N])) for N in (2,3)}
 req(all(a<=b for a,b in en.values()),'global bracket invalid');precision=all(b-a<=F(1,10**7) for a,b in en.values())
 E={0:(F(0),F(0)),1:(F(-4),F(-4)),4:(F('-6.024374478504'),F('-6.024374478503')),**en};H=hull(E)
 mu=F(4966480418591909,4000000000000000)
 if H['pass'] and H['slopes'][-1][3]>=mu:H={'pass':False,'reason':'last slope not strictly below inherited mu*','tentative':H}
 status='AUTHOR PASS' if precision and H['pass'] else 'CERTIFICATE NONWIN'
 report={'status':status,'energy_brackets':en,'precision_gate':precision,'hull':H,'all_blocks':32,'all_pivots':680,'resource':{'wall':now()-START,'RSS_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scratch_bytes':guard(),'CPU':sorted(os.sched_getaffinity(0))}}
 if status=='AUTHOR PASS':
  chain=H['retained'];report['full_sector_chain']=chain+[8]+[16-n for n in reversed(chain)];sl=H['slopes']
  report['full_transitions']=[list(x) for x in sl]+[[4,8,mu,F(496648041859291,400000000000000)],[8,12,F(15503351958140709,400000000000000),F(155033519581408091,4000000000000000)]]+[[16-j,16-i,40-b,40-a] for i,j,a,b in reversed(sl)]
  req(all(a[3]<b[2] for a,b in zip(report['full_transitions'],report['full_transitions'][1:])),'full transition order')
 write('RESULT.json',report)
if __name__=='__main__':
 req(len(sys.argv)==2,'mode')
 if sys.argv[1]=='control':control2()
 elif sys.argv[1]=='target':data,p=propose();exact(data,p)
 else:raise ValueError('bad mode')
