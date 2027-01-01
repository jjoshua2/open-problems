#!/usr/bin/env python3
"""Independent exact bit/CG + literal metric peer, generic fixtures and separately authorized target."""
import argparse,hashlib,json,sys,os,resource,time,itertools,math
from pathlib import Path
from fractions import Fraction as F

def req(x,msg):
    if not x: raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def pairs(xs):
    d={}
    for k,v in xs:
        req(k not in d,'duplicate JSON key');d[k]=v
    return d
def jsonread(b):return json.loads(b,object_pairs_hook=pairs,parse_float=F,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('nonfinite')))
def mat(n,f):return [[f(i,j) for j in range(n)] for i in range(n)]
def ident(n):return mat(n,lambda i,j:int(i==j))
def add(a,b):return mat(len(a),lambda i,j:a[i][j]+b[i][j])
def mul(a,b):return mat(len(a),lambda i,j:sum(x*y for x,y in zip(a[i],(b[k][j] for k in range(len(b))))))
def sc(a,v):return [[v*x for x in row] for row in a]
def sub(a,b):return add(a,sc(b,-1))
def tr(a):return list(map(list,zip(*a)))
def trace(a):return sum(a[i][i] for i in range(len(a)))
def diag(a):return all(a[i][j]==0 for i in range(len(a)) for j in range(len(a)) if i!=j)
def outer(v):return [[a*b for b in v] for a in v]
def zero(n):return mat(n,lambda i,j:0)
def pt(a,mask):
    return mat(len(a),lambda i,j:a[(i&~mask)|(j&mask)][(j&~mask)|(i&mask)])
def reverse(a,mask):
    # iY on each chosen spin: bit complement and parity sign; global sign cancels.
    p=pt(a,mask)
    return mat(len(a),lambda i,j:(-1)**(((i^j)&mask).bit_count())*p[i^mask][j^mask])
def perm(a,order):
    def mapbit(x):return sum(((x>>i)&1)<<order[i] for i in range(len(order)))
    out=zero(len(a))
    for i in range(len(a)):
        for j in range(len(a)):out[mapbit(i)][mapbit(j)]=a[i][j]
    return out
def swap(n,a,b):
    def mp(i):return i^(((1<<a)|(1<<b)) if ((i>>a)^(i>>b))&1 else 0)
    return mat(1<<n,lambda i,j:int(i==mp(j)))
def projector(a,scale,rank):
    req(a==tr(a),'projector Hermitian')
    req(mul(a,a)==sc(a,scale),'projector idempotent')
    req(trace(a)==rank*scale,'projector rank')
def complete_cliques(edges,vertices,cliques,size):
    e={tuple(sorted(x)) for x in edges};c=[tuple(sorted(x)) for x in cliques]
    req(len(e)==len(edges),'duplicate edge')
    req(len(c)==len(set(c)),'duplicate clique')
    req(all(len(x)==size and len(set(x))==size and set(x)<=set(vertices) for x in c),'bad clique')
    count={x:0 for x in e}
    for x in c:
        for p in itertools.combinations(x,2):
            req(p in count,'missing internal edge');count[p]+=1
    req(all(v==1 for v in count.values()),'edge multiplicity')
    return count
def cuts(verts,records):
    req(len(verts)==4 and len(set(verts))==4,'cut vertices')
    expected={tuple(a) for a in itertools.combinations(sorted(verts),2)}
    req(len(records)==len(expected),'cut count')
    seen=set();counts={tuple(x):[0,0,0] for x in itertools.combinations(sorted(verts),2)}
    for a,b in records:
        a=tuple(sorted(a)); b=tuple(sorted(b))
        req(a in expected and len(b)==2 and set(b)==set(verts)-set(a),'cut complement')
        req(a not in seen,'duplicate orientation');seen.add(a)
        for key in counts:
            k=set(key);idx=0 if k<=set(a) else 1 if k<=set(b) else 2;counts[key][idx]+=1
    req(seen==expected and all(v==[1,1,4] for v in counts.values()),'cut incidence')
    return counts
def ratio(num,den):
    req(den>0,'positive denominator');return F(num,den)
def mean_matrix(rows,den):
    req(len(rows)==den,'mean divisor')
    return [[F(sum(row[i][j] for row in rows),den) for j in range(len(rows[0]))] for i in range(len(rows[0]))]
def units(spin,raw):
    req(spin==F(1,2) and raw==4,'spin/raw units')
def reversal_check(D4,D42,mask,sign):
    req(reverse(D42,mask)==add(D42,sc(D4,sign*4)),'D-square reversal sign')
def negativity_bound(e,p2,scope):
    req(scope=='compatible-ground-density-sequence','scope')
    req(p2>=0,'p2 nonnegative');return -F(1,2)-F(4,3)*e+p2
def generic():
    out={}
    def ok(n,x):
        req(bool(x),'generic '+n);out[n]='PASS'
    def reject(n,f,msg):
        try:f()
        except ValueError as e:
            req(str(e)==msg,'wrong rejection '+n);out[n]='REJECT:'+msg;return
        raise ValueError('accepted mutant '+n)
    # Unrelated two-qubit exact Bell projector, product-state expectation and partial transpose.
    bell=outer([1,0,0,1]);projector(bell,2,1)
    W=reverse(bell,2);projector(pt(W,2),2,1)
    ok('unrelated-Bell-positive-and-PT',W[0][0]>=0 and W[0][3]==-1 and W[3][0]==-1)
    reject('rank-mutation',lambda:projector(bell,2,2),'projector rank')
    reject('norm-mutation',lambda:projector(bell,3,1),'projector idempotent')
    bad=add(bell,ident(4))
    reject('missing-projector-support',lambda:projector(bad,2,1),'projector idempotent')
    # Two-bit 4x4 auxiliary deliberately nonsymmetric B-order product.
    T=mat(4,lambda i,j:int(i==1 and j==3))
    ok('PT-involution',pt(pt(T,2),2)==T and reverse(reverse(T,2),2)==T)
    ok('wrong-factor-transpose-detect',pt(T,1)!=pt(T,2))
    # Unrelated two noncommuting 2x2 matrices demonstrate order reversal.
    X=[[0,1],[1,0]];Z=[[1,0],[0,-1]]
    ok('transpose-order',tr(mul(X,Z))==mul(tr(Z),tr(X)))
    ok('wrong-reversal-sign',tr(mul(X,Z))!=mul(tr(X),tr(Z)))
    # Unrelated spin-1/2 versus spin-1/2 pair, not the target four-spin coupled sectors.
    d4=sub(sc(swap(2,0,1),2),ident(4));d42=mul(d4,d4)
    reversal_check(d4,d42,2,1);ok('two-spin-reversal',True)
    reject('wrong-D-square-reversal',lambda:reversal_check(d4,d42,2,-1),'D-square reversal sign')
    # Two invented cliques share exactly one label, arbitrary non-geometric relabeling.
    c=[(10,13,17,20),(20,22,24,31)];v=set(c[0]+c[1])
    edges=[p for t in c for p in itertools.combinations(t,2)]
    ok('toy-clique-cover',len(complete_cliques(edges,v,c,4))==12)
    reject('removed-edge',lambda:complete_cliques(edges[:-1],v,c,4),'missing internal edge')
    reject('duplicate-edge',lambda:complete_cliques(edges+[edges[0]],v,c,4),'duplicate edge')
    reject('duplicate-clique',lambda:complete_cliques(edges,v,c+[c[0]],4),'duplicate clique')
    c2=[c[0],(17,20,22,24)];e2=sorted({p for t in c2 for p in itertools.combinations(t,2)})
    reject('shared-edge-multiplicity',lambda:complete_cliques(e2,v,c2,4),'edge multiplicity')
    t=c[0];cr=[(a,tuple(x for x in t if x not in a)) for a in itertools.combinations(t,2)]
    ok('cut-six',len(cuts(t,cr))==6)
    reject('only-one-orientation',lambda:cuts(t,cr[:3]),'cut count')
    reject('wrong-complement',lambda:cuts(t,[(cr[0][0],cr[0][0])]+cr[1:]),'cut complement')
    reject('duplicate-orientation',lambda:cuts(t,[cr[0]]+cr[:-1]),'duplicate orientation')
    M=[[[1]],[[3]]]
    ok('toy-mean',mean_matrix(M,2)==[[2]])
    reject('wrong-average-divisor',lambda:mean_matrix(M,1),'mean divisor')
    units(F(1,2),4)
    reject('wrong-Pauli-scale',lambda:units(F(1,2),1),'spin/raw units')
    reject('wrong-spin',lambda:units(F(1),4),'spin/raw units')
    reject('bad-p2-sign',lambda:negativity_bound(F(-1,7),F(-1,20),'compatible-ground-density-sequence'),'p2 nonnegative')
    reject('thermal-extrapolation',lambda:negativity_bound(F(-1,7),0,'thermal'),'scope')
    reject('small-finite-extrapolation',lambda:negativity_bound(F(-1,7),0,'small-finite'),'scope')
    reject('zero-denominator',lambda:ratio(1,0),'positive denominator')
    ok('ground-sequence-toy-sign',negativity_bound(F(-1,7),F(1,20),'compatible-ground-density-sequence')>
       negativity_bound(F(-1,7),0,'compatible-ground-density-sequence'))
    # Universal four-spin algebra, not source geometry or target U: all mutations
    # go through the same actual validator as the eventual independent target.
    local();ok('universal-CG-matrix-proof',True)
    reject('actual-Q-rank',lambda:local('Q-rank'),'projector rank')
    reject('actual-Q-missing-support',lambda:local('Q-omit-support'),'projector idempotent')
    reject('actual-W-sign',lambda:local('W-sign'),'projector idempotent')
    reject('actual-PT-one-B',lambda:local('PT-one-B'),'both-B partial transpose required')
    reject('actual-D-reversal-sign',lambda:local('D-reversal-sign'),'D-square reversal sign')
    reject('actual-secondary-projector',lambda:local('wrong-secondary'),'projector idempotent')
    reject('actual-old-norm',lambda:local('old-norm'),'old PT spectral polynomial')
    reject('actual-twirl-divisor',lambda:local('twirl-divisor'),'six-cut W exact twirl')
    reject('actual-twirl-missing-cut',lambda:local('twirl-missing-cut'),'six-cut W exact twirl')
    reject('actual-Pauli-scale',lambda:local('Pauli-scale'),'six-cut W exact twirl')
    return out

def local(mutation=None):
    # Independent exact CG construction: unnormalised pair triplets (norm squared 1,2,1).
    pair=[[1,0,0,0],[0,1,1,0],[0,0,0,1]]
    norms=[1,2,1]
    def tensor(a,b):return [a[i&3]*b[i>>2] for i in range(16)]
    Q4=zero(16);vectors=[]
    for a,b in itertools.combinations(range(3),2):
        x=tensor(pair[a],pair[b]);y=tensor(pair[b],pair[a]);v=[i-j for i,j in zip(x,y)]
        n=sum(i*i for i in v);req(n==2*norms[a]*norms[b] and 4%n==0,'CG norm')
        Q4=add(Q4,sc(outer(v),4//n));vectors.append(v)
    if mutation=='Q-rank':projector(Q4,4,1)
    if mutation=='Q-omit-support':Q4=add(Q4,ident(16))
    projector(Q4,4,3)
    req(all(sum(a*b for a,b in zip(x,y))==0 for x,y in itertools.combinations(vectors,2)),'CG orthogonal')
    I=ident(16);H4=zero(16);J=zero(16);D4=zero(16)
    for a,b in itertools.combinations(range(4),2):
        S=swap(4,a,b);term=sub(sc(S,2),I);J=add(J,S);H4=add(H4,term)
        if a<2<=b:D4=add(D4,term)
    P_A2=add(I,swap(4,0,1));P_B2=add(I,swap(4,2,3));P4=mul(P_A2,P_B2)
    projector(P4,4,9)
    P2_24=mul(J,sub(J,sc(I,2)));projector(P2_24,24,5)
    P0_12=mul(sub(J,sc(I,2)),sub(J,sc(I,6)));projector(P0_12,12,2)
    # Q4 = 4 P(2−D−D²)/2, clearing positive denominator 32.
    D42=mul(D4,D4);req(sc(Q4,32)==mul(P4,sub(sub(sc(I,32),sc(D4,4)),D42)),'CG vs polynomial Q')
    W4=reverse(Q4,12)
    if mutation=='W-sign':W4=sc(W4,-1)
    Ptw=pt(W4,4 if mutation=='PT-one-B' else 12)
    if mutation=='PT-one-B':req(Ptw==pt(W4,12),'both-B partial transpose required')
    projector(Ptw,4,3)
    reversal_check(D4,D42,12,-1 if mutation=='D-reversal-sign' else 1)
    req(reverse(D4,12)==sc(D4,-1),'D reversal')
    req(sc(W4,32)==mul(P4,sub(sc(I,32),D42)),'W polynomial')
    # Explicit coupled triplet-triplet singlet with integer amplitudes (norm squared12).
    vv=[2*x+2*y-z for x,y,z in zip(tensor(pair[0],pair[2]),tensor(pair[2],pair[0]),tensor(pair[1],pair[1]))]
    PP12=outer(vv)
    if mutation=='wrong-secondary':PP12=outer([1]+[0]*15)
    projector(PP12,12,1)
    req(mul(J,PP12)==zero(16),'CG singlet')
    req(mul(P4,PP12)==sc(PP12,4),'CG triplet support')
    req(sum(W4[i][j]*vv[i]*vv[j] for i in range(16) for j in range(16))==-48,'singlet negative witness')
    req(all(W4[i][i]>=0 for i in range(16)),'basis product cuts')
    old4=add(sc(P_A2,2),D4)
    oldPT=reverse(old4,12)
    # Old PT spectrum in full 16: 0,4,8,12 scaled. Polynomial and a norm-3 eigenvector.
    poly=oldPT
    for k in ((4,8,8) if mutation=='old-norm' else (4,8,12)):poly=mul(poly,sub(oldPT,sc(I,k)))
    req(poly==zero(16) and oldPT==tr(oldPT),'old PT spectral polynomial')
    req([sum(oldPT[i][j]*vv[j] for j in range(16)) for i in range(16)]==[12*x for x in vv],'old norm3 attained')
    maps=[];Ws=[];Qs=[];Os=[]
    for a in itertools.combinations(range(4),2):
        b=tuple(x for x in range(4) if x not in a);o=a+b
        maps.append([list(a),list(b)]);Ws.append(perm(W4,o));Qs.append(perm(PP12,o));Os.append(perm(old4,o))
    cuts(tuple(range(4)),maps)
    def ssum(rows):
        r=zero(16)
        for a in rows:r=add(r,a)
        return r
    sw=ssum(Ws);sq=ssum(Qs);so=ssum(Os)
    if mutation=='twirl-divisor':sw=sc(sw,2)
    if mutation=='twirl-missing-cut':sw=sub(sw,Ws[-1])
    if mutation=='Pauli-scale':H4=sc(H4,4)
    req(sw==sub(add(sc(I,12),sc(H4,4)),P2_24),'six-cut W exact twirl')
    req(sq==sc(P0_12,3),'six-cut singlet exact twirl')
    req(so==add(sc(I,18),sc(H4,5)),'six-cut old exact twirl')
    return {'CG_vectors':vectors,'Q4':Q4,'W4':W4,'W_PT4':pt(W4,12),'H4':H4,'P2_24':P2_24,'P0_12':P0_12,
            'P110_12':PP12,'old4':old4,'old_PT4':oldPT,'cut_maps':maps,'cut_W4':Ws,'cut_P110_12':Qs,'cut_old4':Os,
            'sum_W4':sw,'sum_P110_12':sq,'sum_old4':so}
def geometry():
    # Alternate metric-first displacement census in FCC primitive coordinates.
    delta=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
    shifts=[]
    for a in range(4):
        for b in range(4):
            for x,y,z in itertools.product(range(-2,3),repeat=3):
                v=(4*(y+z)+delta[b][0]-delta[a][0],4*(x+z)+delta[b][1]-delta[a][1],4*(x+y)+delta[b][2]-delta[a][2])
                if sum(i*i for i in v)==8:shifts.append((a,b,x,y,z))
    req(all(sum(a==x[0] for x in shifts)==6 for a in range(4)),'metric degree')
    L=3;sites=list(itertools.product(range(L),range(L),range(L),range(4)));idx={x:i for i,x in enumerate(sites)}
    edges=set()
    for r in sites:
        x,y,z,a=r
        for aa,b,dx,dy,dz in shifts:
            if aa==a:
                i=idx[r];j=idx[((x+dx)%L,(y+dy)%L,(z+dz)%L,b)];req(i!=j,'alias');edges.add(tuple(sorted((i,j))))
    nbr=[set() for _ in sites]
    for i,j in edges:nbr[i].add(j);nbr[j].add(i)
    req(all(len(r)==6 for r in nbr),'quotient degree')
    tetra=set()
    for i,ns in enumerate(nbr):
        for k in itertools.combinations(sorted(ns),3):
            if all(b in nbr[a] for a,b in itertools.combinations(k,2)):tetra.add(tuple(sorted((i,)+k)))
    complete_cliques(sorted(edges),range(len(sites)),sorted(tetra),4)
    req(all(sum(i in t for t in tetra)==2 for i in range(len(sites))),'two tetra/site')
    # Cross-check metric clique set against independent diamond endpoint formula.
    offsets=((0,0,0),(-1,0,0),(0,-1,0),(0,0,-1));ends={}
    for i,(x,y,z,a) in enumerate(sites):
        dx,dy,dz=offsets[a]
        for end in ((0,x,y,z),(1,(x+dx)%L,(y+dy)%L,(z+dz)%L)):ends.setdefault(end,[]).append(i)
    req({tuple(sorted(v)) for v in ends.values()}==tetra,'endpoint vs metric cliques')
    tc=0;count=[0,0,0]
    for t in sorted(tetra):
        rows=[(a,tuple(i for i in t if i not in a)) for a in itertools.combinations(t,2)]
        c=cuts(t,rows);tc+=len(rows)
        for vv in c.values():
            for j in range(3):count[j]+=vv[j]
    N=len(sites);M=len(tetra)
    req(N==4*L**3 and 2*M==N and len(edges)==3*N and tc==6*M and count==[6*M,6*M,24*M],'geometry weights')
    return {'L':L,'N':N,'M':M,'shifts':shifts,'sites':sites,'edges':sorted(edges),'tetra':sorted(tetra),'cuts':tc,'incidence':count}
def resource_guard():
    soft,hard=resource.getrlimit(resource.RLIMIT_AS)
    req(0<soft<=128*1024**2 and 0<hard<=128*1024**2,'address space hard/soft')
    req(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<128*1024,'RSS')
    total=0
    for path in Path('.').rglob('*'):
        req(not path.is_symlink(),'scratch symlink')
        if path.is_file():total+=path.stat().st_size
    req(total<16*1024**2,'scratch cap')
def manifest(raw):
    covered=set()
    for line in raw.decode('ascii').splitlines():
        h,n=line.split('  ',1);p=Path(n)
        req(n not in covered and not p.is_absolute() and '..' not in p.parts and p.is_file() and not p.is_symlink(),'prelock path')
        req(sha(p.read_bytes())==h,'prelock hash '+n);covered.add(n)
    req({'checker.py','GENERIC.json','official.json','UPPER-README.md','TRIPLET-AUDIT.md','TRIPLET-README.md','TRIPLET-ROWS.json','DESIGN.md','REVIEW.md','CLAIM.md','INPUT.json'}<=covered,'prelock required files')
def guard(e,inp,auth,plsha,authsha):
    req(set(inp)=={'claim_commit','start_epoch','hard_epoch','cap_seconds','cpu','source','U','generic_sha256','design_sha256','review_sha256','claim_sha256'},'input schema')
    req(all(type(inp[k]) is int for k in ('start_epoch','hard_epoch','cap_seconds','cpu')),'input integer')
    st,hard,cap,cpu=(inp[k] for k in ('start_epoch','hard_epoch','cap_seconds','cpu'))
    req(hard-st==cap==180 and cpu==3 and st<=time.time()<hard and os.sched_getaffinity(0)=={cpu},'clock/affinity')
    resource_guard()
    req(os.environ.get('ROOT_TARGET_AUTH_SHA256')==authsha,'root token env')
    req(sha(Path('GENERIC.json').read_bytes())==inp['generic_sha256'],'generic receipt hash')
    g=jsonread(Path('GENERIC.json').read_bytes())
    req(g.get('status')=='PASS' and set(g)=={'status','cases'} and set(g['cases'])=={"unrelated-Bell-positive-and-PT","PT-involution","wrong-factor-transpose-detect","transpose-order","wrong-reversal-sign","two-spin-reversal","toy-clique-cover","cut-six","toy-mean","ground-sequence-toy-sign","universal-CG-matrix-proof","rank-mutation","norm-mutation","missing-projector-support","wrong-D-square-reversal","removed-edge","duplicate-edge","duplicate-clique","shared-edge-multiplicity","only-one-orientation","wrong-complement","duplicate-orientation","wrong-average-divisor","wrong-Pauli-scale","wrong-spin","bad-p2-sign","thermal-extrapolation","small-finite-extrapolation","zero-denominator","actual-Q-rank","actual-Q-missing-support","actual-W-sign","actual-PT-one-B","actual-D-reversal-sign","actual-secondary-projector","actual-old-norm","actual-twirl-divisor","actual-twirl-missing-cut","actual-Pauli-scale"} and all(g['cases'][k]=='PASS' for k in ["unrelated-Bell-positive-and-PT","PT-involution","wrong-factor-transpose-detect","transpose-order","wrong-reversal-sign","two-spin-reversal","toy-clique-cover","cut-six","toy-mean","ground-sequence-toy-sign","universal-CG-matrix-proof"]) and all(g['cases'][k].startswith('REJECT:') for k in ["rank-mutation","norm-mutation","missing-projector-support","wrong-D-square-reversal","removed-edge","duplicate-edge","duplicate-clique","shared-edge-multiplicity","only-one-orientation","wrong-complement","duplicate-orientation","wrong-average-divisor","wrong-Pauli-scale","wrong-spin","bad-p2-sign","thermal-extrapolation","small-finite-extrapolation","zero-denominator","actual-Q-rank","actual-Q-missing-support","actual-W-sign","actual-PT-one-B","actual-D-reversal-sign","actual-secondary-projector","actual-old-norm","actual-twirl-divisor","actual-twirl-missing-cut","actual-Pauli-scale"]),'generic receipt')
    for file,k in (('DESIGN.md','design_sha256'),('REVIEW.md','review_sha256'),('CLAIM.md','claim_sha256')):
        req(sha(Path(file).read_bytes())==inp[k],'input artifact pin '+file)
    exp={'status':'PASS','token':'ROOT-AUTHORIZED-TARGET-ONLY','lane':'B','claim_commit':inp['claim_commit'],
         'start_epoch':st,'hard_epoch':hard,'cap_seconds':cap,'cpu':cpu,'input_sha256':e,
         'checker_sha256':sha(Path(__file__).read_bytes()),'prelock_sha256':plsha}
    req(auth==exp and all(type(auth[k]) is int for k in ('start_epoch','hard_epoch','cap_seconds','cpu')),'authorization')
def target(inp):
    s=inp['source']
    req(set(s)=={'official_sha','upper_git','prior_geometry_git','official_path','upper_path','geometry_path','prior_readme_git','prior_rows_git'},'source schema')
    pins={'official':'94098c095d1818765e1a2544a536fcebc9a6684d','upper':'1165e280ca2aeabfdd49aedc8721977ea51c588c','geometry':'2424aff0f8525118c07cb9c170d9ca49110f5a55'}
    req(s['official_sha']==pins['official'] and s['upper_git']==pins['upper'] and s['prior_geometry_git']==pins['geometry'],'source pins')
    req(s['official_path']=='official.json' and s['upper_path']=='UPPER-README.md' and s['geometry_path']=='TRIPLET-AUDIT.md','fixed source paths')
    req(s['prior_readme_git']=='384a14148ea64de2d4f2810b0a8b5c4aa58c7a29' and s['prior_rows_git']=='dd3de59e00b4a260275aef8650d9cd3b066ef579','prior source pins')
    req(git(Path('TRIPLET-README.md').read_bytes())==s['prior_readme_git'] and git(Path('TRIPLET-ROWS.json').read_bytes())==s['prior_rows_git'],'prior source bytes')
    raw={}
    for k in pins:
        p=Path(s[k+'_path']);req(not p.is_absolute() and '..' not in p.parts and p.is_file() and not p.is_symlink(),'source path')
        b=p.read_bytes();req(git(b)==pins[k],'source Git blob '+k);raw[k]=b
    obj=jsonread(raw['official']);req(obj['model']=='Heisenberg' and obj['lattice']=='pyrochlore' and obj['n_sites']=='inf' and obj['boundary']=='TDL' and obj['params']=={} and obj['instance_id']=='Heisenberg/pyrochlore_inf','model')
    req('upper −.4886423' in raw['upper'].decode() and 'Raw QMBL factor4' in raw['upper'].decode(),'active U units')
    req('2,000 directed offset' in raw['geometry'].decode() and 'N/2 tetra,3N distinct bonds' in raw['geometry'].decode(),'prior geometry scope')
    U=F(inp['U']);req(U==F(-4886423,10000000),'locked U')
    units(F(1,2),4)
    geom=geometry();loc=local()
    lb=negativity_bound(U,F(0),'compatible-ground-density-sequence')
    old=max(F(0),-(F(3,4)+F(5,3)*U)/3)
    sec=-F(1,4)-U;gain=lb-old
    gates={'primary':lb>=F(3,20),'norm1_gain':gain>=F(1,10),'secondary_interpretation':sec>=F(23,100)}
    return {'status':'PASS' if all(gates.values()) else 'NONWIN','gates':gates,'U':U,'negativity_lower':lb,'old_comparator':old,'gain':gain,'secondary':sec,'geometry':geom,'local':loc,
            'scope':'compatible ground-energy-density sequences, averaged tetra pair cut only'}
def main():
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['generic','target'])
    for k in ('input','input-sha256','auth','auth-sha256','prelock','prelock-sha256'):p.add_argument('--'+k)
    a=p.parse_args()
    if a.mode=='generic':
        req(all(getattr(a,k) is None for k in ('input','input_sha256','auth','auth_sha256','prelock','prelock_sha256')),'generic target argument')
        resource_guard();r={'status':'PASS','cases':generic()};resource_guard()
    else:
        req(all(getattr(a,k) is not None for k in ('input','input_sha256','auth','auth_sha256')),'target arguments')
        ib=Path(a.input).read_bytes();ab=Path(a.auth).read_bytes()
        req(sha(ib)==a.input_sha256 and sha(ab)==a.auth_sha256,'externally pinned input/auth')
        req(Path(a.input)==Path('INPUT.json') and Path(a.prelock)==Path('PRELOCK.sha256'),'fixed input/prelock paths')
        pb=Path(a.prelock).read_bytes();req(sha(pb)==a.prelock_sha256,'externally pinned prelock');manifest(pb)
        inp=jsonread(ib);au=jsonread(ab);guard(a.input_sha256,inp,au,a.prelock_sha256,a.auth_sha256)
        r=target(inp)
        resource_guard();req(time.time()<inp['hard_epoch'] and os.sched_getaffinity(0)=={inp['cpu']},'terminal clock/CPU')
    print(json.dumps(r,sort_keys=True,default=str))
if __name__=='__main__':main()
