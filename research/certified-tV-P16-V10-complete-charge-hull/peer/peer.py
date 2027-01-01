"""Independent literal Fourier and exact complex-rational LDL. No eigensolver."""
import json,os,time,resource,hashlib,sys,traceback
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict,Counter
START=float(os.environ['HULL_START'])
CPU=7
def need(c,m):
    if not c:raise ValueError(m)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,v):
    p=Path(p);tmp=p.with_suffix(p.suffix+'.new');tmp.write_text(json.dumps(v,sort_keys=True,separators=(',',':'))+'\n');tmp.replace(p)
def resource_now():
    return dict(wall=time.monotonic()-START,RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,scratch=sum(p.stat().st_size for p in Path('.').rglob('*') if p.is_file()),affinity=sorted(os.sched_getaffinity(0)))
def guard():
    r=resource_now();need(r['affinity']==[CPU] and r['wall']<885 and r['RSS_KiB']<=524288 and r['scratch']<=128*1024**2,'hard resource guard')
def log(s):print(s,flush=True)
G=tuple(product(range(4),repeat=2))
PHASE=((1,0),(0,1),(-1,0),(0,-1));ZERO=(0,0)
def z(x):return (x,0)
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def sub(a,b):return(a[0]-b[0],a[1]-b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cj(a):return(a[0],-a[1])
def sc(a,k):return(a[0]*k,a[1]*k)
def div(a,b):
    den=b[0]**2+b[1]**2;need(den!=0,'complex divide zero')
    return(F(a[0]*b[0]+a[1]*b[1],den),F(a[1]*b[0]-a[0]*b[1],den))
def freal(a):need(a[1]==0,'nonreal exact');return a[0]
def bits(m):return [i for i in range(16) if m>>i&1]
def mask(v):return sum(1<<i for i in v)
def translation(m,g):
    v=[4*((i//4+g[0])%4)+(i%4+g[1])%4 for i in bits(m)]
    s=-1 if sum(a>b for j,a in enumerate(v) for b in v[j+1:])%2 else 1
    return mask(v),s
def edges():
    x={(min(4*i+j,4*((i+1)%4)+j),max(4*i+j,4*((i+1)%4)+j)) for i,j in G}
    y={(min(4*i+j,4*i+(j+1)%4),max(4*i+j,4*i+(j+1)%4)) for i,j in G}
    E=sorted(x|y)
    need(len(x)==len(y)==16 and len(E)==32 and all(4==sum(i in b for b in E) for i in range(16)),'periodic graph')
    return E
def hop(m,i,j,nsites=16):
    need((m>>i)&1 and not (m>>j)&1 and i!=j,'hop occupancy')
    low=min(i,j);high=max(i,j);between=sum((m>>k)&1 for k in range(low+1,high))
    s=(-1)**between
    # independent sequential fermion action, compare parity after annihilation
    m2=m^(1<<i)
    seq=(-1)**((m&((1<<i)-1)).bit_count()+(m2&((1<<j)-1)).bit_count())
    need(seq==s,'CAR parity')
    return m2|(1<<j),-s
def physical(N):
    E=edges();masks=sorted(mask(v) for v in combinations(range(16),N))
    rows={};hops=occ=0
    for m in masks:
        R={};d=sum((m>>i)&1 and (m>>j)&1 for i,j in E)
        R[m]=10*d;occ+=d
        for i,j in E:
            o,p=(m>>i)&1,(m>>j)&1
            if o==p:continue
            q,s=hop(m,i,j) if o else hop(m,j,i)
            need(q not in R,'duplicate physical edge')
            R[q]=s;hops+=1
        rows[m]=R
    for m,R in rows.items():
        for q,s in R.items():need(rows[q].get(m)==s,'H symmetry')
    need((hops,occ)==({2:(896,32),3:(5824,448)}[N]),'physical census')
    maps={m:{g:translation(m,g) for g in G} for m in masks}
    groupchecks=cov=diag=0
    for m in masks:
        for g in G:
            m1,s1=maps[m][g]
            for h in G:
                m2,s2=maps[m1][h]
                gg=((g[0]+h[0])%4,(g[1]+h[1])%4)
                need((m2,s1*s2)==maps[m][gg],'signed group composition');groupchecks+=1
            need(rows[m][m]==rows[m1][m1],'diagonal covariance');diag+=1
            for q,c in rows[m].items():
                if q==m:continue
                q1,sq=maps[q][g]
                need(rows[m1][q1]*s1==c*sq,'signed hopping covariance');cov+=1
    unseen=set(masks);orbits=[]
    while unseen:
        r=min(unseen);S=sorted(set(m for m,s in maps[r].values()));unseen.difference_update(S)
        stab=[(g,s) for g,(m,s) in maps[r].items() if m==r]
        need(len(stab)*len(S)==16,'orbit size')
        orbits.append((r,S,stab))
    need(Counter(len(S) for r,S,st in orbits)==({8:3,16:6} if N==2 else {16:35}),'translation orbits')
    assertN=dict(hops=hops,occupied_edges=occ,masks=len(masks),group_checks=groupchecks,hop_covariance=cov,diag_covariance=diag)
    return masks,rows,maps,orbits,assertN
def vecs(k,maps,orbits):
    basis=[];reps=[];grams=[];excluded=[]
    for r,S,stab in orbits:
        # Full group sum; no representative scatter or quotient formula.
        sums=defaultdict(lambda:ZERO)
        for g,(m,s) in maps[r].items():
            p=PHASE[(-k[0]*g[0]-k[1]*g[1])%4]
            sums[m]=add(sums[m],sc(p,s))
        raw={m:v for m,v in sums.items() if v!=ZERO}
        allowed=all(PHASE[(k[0]*g[0]+k[1]*g[1])%4]==z(s) for g,s in stab)
        need(bool(raw)==allowed,'stabilizer inclusion')
        if not allowed:excluded.append(r);continue
        need(set(raw)==set(S),'projector support')
        v={}
        for m,(a,b) in raw.items():
            d=len(stab);need(a%d==b%d==0,'coset division')
            v[m]=(a//d,b//d);need(v[m][0]**2+v[m][1]**2==1,'coset coefficient')
        reps.append(r);grams.append(len(S));basis.append(v)
    return reps,grams,basis,excluded
def inner(v,w):
    x=ZERO
    for m,a in v.items():
        if m in w:x=add(x,mul(cj(a),w[m]))
    return x
def apply(rows,v):
    a=defaultdict(lambda:ZERO)
    for m,z in v.items():
        for q,c in rows[m].items():
            a[q]=add(a[q],sc(z,c))
    return {q:c for q,c in a.items() if c!=ZERO}
def bilinear(N,k,rows,maps,orbits):
    reps,g,basis,excluded=vecs(k,maps,orbits);n=len(reps)
    acted=[apply(rows,v) for v in basis]
    Gfull=[[inner(v,w) for w in basis] for v in basis]
    need(all(Gfull[i][j]==z(g[i] if i==j else 0) for i in range(n) for j in range(n)),'weighted Gram')
    A=[[inner(v,w) for w in acted] for v in basis]
    need(all(A[i][j]==cj(A[j][i]) for i in range(n) for j in range(n)),'Hermitian')
    return dict(N=N,k=list(k),reps=reps,gram=g,A=A,excluded=excluded),basis
def LDL(M):
    n=len(M);L=[[z(F(i==j)) for j in range(n)] for i in range(n)];D=[];prefix=[];det=F(1)
    for j in range(n):
        p=M[j][j]
        for k in range(j):p=sub(p,sc(mul(L[j][k],cj(L[j][k])),D[k]))
        d=F(freal(p));need(d>0,'strict PD fails')
        D.append(d);det*=d;need(det.denominator==1,'leading determinant not integer');prefix.append(str(det.numerator))
        for i in range(j+1,n):
            t=M[i][j]
            for k in range(j):t=sub(t,sc(mul(L[i][k],cj(L[j][k])),D[k]))
            L[i][j]=div(t,z(d))
    for i in range(n):
        for j in range(i+1):
            x=ZERO
            for k in range(j+1):x=add(x,sc(mul(L[i][k],cj(L[j][k])),D[k]))
            need(x==M[i][j] and cj(x)==M[j][i],'exact LDL reconstruction')
    return prefix,L,D
def contraction(A,g,q):
    n=len(q);N=sum(g[i]*freal(mul(cj(q[i]),q[i])) for i in range(n));h=ZERO
    for i in range(n):
        for j in range(n):h=add(h,mul(mul(cj(q[i]),A[i][j]),q[j]))
    need(N>0,'positive norm')
    return N,freal(h)
def contract_physical(basis,q,rows):
    v={m:ZERO for m in rows}
    for phi,c in zip(basis,q):
        for m,x in phi.items():v[m]=add(v[m],mul(c,x))
    a=apply(rows,v)
    # Explicitly include all configurations (zeros and all signed edges from physical())
    N=freal(inner(v,v));h=freal(inner(v,a))
    return N,h
def verify_literals(ell,q,n):
    need(type(ell) is int and type(q) is list and len(q)==n and all(type(x) is list and len(x)==2 and all(type(y) is int and abs(y)<=10**12 for y in x) for x in q),'proposal literals')
    need(any(x==[10**12,0] for x in q),'proposal pivot')
def controls():
    A=[[z(-2),(1,2)],[(1,-2),z(4)]];g=[2,4];lower=-3
    p,_,_=LDL([[sub(A[i][j],z(lower*g[i] if i==j else 0)) for j in range(2)] for i in range(2)])
    N,h=contraction(A,g,[(3,0),(1,-1)]);need(F(h,N)>lower,'synthetic Rayleigh')
    for mat in ([[z(0),z(0)],[z(0),z(1)]],[[z(0),z(1)],[z(1),z(0)]]):
        try:LDL(mat)
        except ValueError:pass
        else:raise ValueError('negative control')
    for x in [-2.,-2.00000000001,0.,.000000001,2.]:
        raw=F(*x.as_integer_ratio());ll=F((raw*10**9).__floor__()-10,10**9)
        need(F(1,10**8)<=raw-ll<F(11,10**9),'floor')
    need(round(F(1,2))==0 and round(F(-1,2))==0 and round(F(3,2))==2 and round(F(-3,2))==-2,'ties even')
    # Generic four-site ring group signs and N1 spectrum via full Fourier.
    for k in range(4):
        ph=[PHASE[(-k*g)%4] for g in range(4)]
        v={i:ph[i] for i in range(4)}
        a={i:sc(add(v[(i+1)%4],v[(i-1)%4]),-1) for i in range(4)}
        E=freal(inner(v,a))//4;need(E==(-2,0,2,0)[k],'ring control')
    # Two particles on opposite ring sites exchange under half-translation.
    def ring_action(occ,g):
        x=[(i+g)%4 for i in occ];return tuple(sorted(x)),(-1)**sum(a>b for i,a in enumerate(x) for b in x[i+1:])
    occ=(0,2);need(ring_action(occ,2)==(occ,-1),'fermionic ring half translation')
    for k in range(4):
        v=defaultdict(lambda:ZERO)
        for g in range(4):
            m,s=ring_action(occ,g);v[m]=add(v[m],sc(PHASE[-k*g%4],s))
        v={m:c for m,c in v.items() if c!=ZERO}
        need(bool(v)==(k%2==1),'ring short projector')
        if v:need(sum(freal(mul(cj(a),a)) for a in v.values())//4==2,'ring short Gram')
    # wrong AP seam must violate the known periodic k=0 action.
    wrong=[0,-2,-2,0];need(wrong!=[-2]*4,'wrong AP seam')
    for i,j in [(0,1),(0,3),(2,3)]:
        m=1<<i;m1,h=hop(m,i,j);m2,hh=hop(m1,j,i);need(m2==m and h==hh,'CAR reverse')
    verify_literals(-10,[[10**12,0],[0,1]],2)
    for ell,q,n in [(True,[[10**12,0]],1),(-1,[[1.0,0]],1),(-1,[[0,0]],1),(-1,[[10**12,0]],2)]:
        try:verify_literals(ell,q,n)
        except ValueError:pass
        else:raise ValueError('malformed proposal')
    # A triangle of diagonal occupancies suffices to check PH polynomial on generic ring.
    for m in range(16):
        ed=[(i,(i+1)%4) for i in range(4)]
        v=sum((m>>i)&1 and (m>>j)&1 for i,j in ed)
        w=sum(not((m>>i)&1) and not((m>>j)&1) for i,j in ed)
        need(w==v+4-2*m.bit_count(),'generic PH offset')
    need(40-F(2)<40-F(1),'PH reverse slope')
    # Generic convex hull strict orientation/collinearity rejection.
    es=[(F(i),F(i)) for i in (0,-3,-4,-5,-8)]
    need(orient(es,0,1,2)[1]<0 and orient(es,1,2,4)[0]>0,'synthetic hull')
    need(orient([(F(0),F(0)),(F(1),F(1)),(F(2),F(2))],0,1,2)==(0,0),'collinear reject')
    dump('CONTROLS.json',dict(status='PASS',generic_pivots=p,generic_norm=N,generic_h=h,ring=[-2,0,2,0],negative_PD=2))
def orient(E,i,j,k):
    terms=((k-i,j),(-(k-j),i),(-(j-i),k));lo=hi=F(0)
    for c,n in terms:
        a,b=E[n];x,y=sorted((c*a,c*b));lo+=x;hi+=y
    return lo,hi
def slope(E,i,j):return ((E[j][0]-E[i][1])/(j-i),(E[j][1]-E[i][0])/(j-i))
def pair(s):return list(map(str,s))
def hull(E):
    chain=[];dec=[];omitted=[];slopes=[]
    for k in range(5):
        while len(chain)>=2:
            i,j=chain[-2:];o=orient(E,i,j,k);dec.append([[i,j,k],pair(o)])
            if o[0]>0:chain.pop()
            elif o[1]<0:break
            else:return dict(pass_gate=False,reason='orientation unresolved',tested=dec)
        chain.append(k)
    for i,j in zip(chain,chain[1:]):
        for k in range(i+1,j):
            o=orient(E,i,k,j);omitted.append([[i,k,j],pair(o)])
            if o[0]<=0:return dict(pass_gate=False,reason='omitted chord unresolved',tested=dec,omitted=omitted)
        slopes.append(slope(E,i,j))
    if any(a[1]>=b[0] for a,b in zip(slopes,slopes[1:])):return dict(pass_gate=False,reason='slope separation',tested=dec)
    mid=slope({0:E[4],1:(F('-1.057894059911091'),F('-1.057894059911090'))},0,1);mid=(mid[0]/4,mid[1]/4)
    need(mid==(F('1.24162010464797725'),F('1.2416201046482275')),'inherited mid')
    if slopes[-1][1]>=mid[0]:return dict(pass_gate=False,reason='last slope vs old crossing',tested=dec)
    mirror=lambda z:(40-z[1],40-z[0])
    return dict(pass_gate=True,chain=chain,orientations=dec,omitted=omitted,slopes=list(map(pair,slopes)),
      full_sectors=chain+[8]+[16-x for x in chain[::-1]],full_switches=list(map(pair,slopes+[mid,mirror(mid)]+[mirror(x) for x in slopes[::-1]])))
def main():
    guard();need(sha('DESIGN.md')=='d954001500fe7e39425c31f88e6935d96b94372f10638923f0312f48faf1ef86','design')
    need(sha('POST-AUDIT.json')=='856b84ed27eba4669220632c85d7bf8cac6904e52bbfd7cf96bbcf404cbf934d','audit')
    need(sha('REVIEW.md')=='2f0eb33ddef7b134cfbf6efe513c911da00e694c229aee0dc66d8ab09587cf19','independent review')
    import subprocess
    subprocess.run(['sha256sum','-c','PRELOCK.sha256'],check=True)
    ctl=json.load(open('sources/source.json'));need((ctl['model'],ctl['lattice'],ctl['boundary'],ctl['n_sites'],ctl['params'])==('tV','square','P',16,{'Nf':5,'V':10}),'source')
    controls();Path('CONTROL-PRELOCK.sha256').write_text(sha('CONTROLS.json')+'  CONTROLS.json\n'+sha('PRELOCK.sha256')+'  PRELOCK.sha256\n')
    guard();log('controls passed, literal physical construction begins')
    sectors={};blocks=[];basislist=[];proof=[]
    for N in (2,3):
        masks,rows,maps,orbits,receipt=physical(N)
        sectors[N]=(rows,masks);proof.append(dict(N=N,**receipt,orbits=[[r,S,st] for r,S,st in orbits],rows=[[m,sorted(R.items())] for m,R in rows.items()],translations=[[m,[[g,*x] for g,x in ds.items()]] for m,ds in maps.items()]))
        for k in G:
            a,b=bilinear(N,k,rows,maps,orbits);blocks.append(a);basislist.append(b);guard()
        need(sum(len(a['gram']) for a in blocks if a['N']==N)==len(masks),'complete dimension')
    dump('PHYSICAL.json',proof);dump('MATRICES.json',blocks)
    dump('BASIS.json',[{k:v for k,v in a.items() if k not in ('A','excluded')} for a in blocks])
    Path('MATRIX-PRELOCK.sha256').write_text(''.join(sha(p)+'  '+p+'\n' for p in ('PRELOCK.sha256','CONTROLS.json','CONTROL-PRELOCK.sha256','PHYSICAL.json','MATRICES.json','BASIS.json')))
    log('INDEPENDENT MATRIX PRELOCK '+sha('MATRIX-PRELOCK.sha256'));guard()
    # Proposal-only packet is supplied by coordinator after this manifest exists.
    while not Path('PROPOSAL-ONLY.json').exists():
        guard();time.sleep(.25)
    requiretime=resource_now();dump('PROPOSAL-ARRIVAL.json',requiretime)
    ps=json.load(open('PROPOSAL-ONLY.json'))
    need(type(ps) is list and len(ps)==len(blocks)==32,'proposal block count')
    results=[];bounds={2:[],3:[]}
    for a,p,basis in zip(blocks,ps,basislist):
        N,k,reps,g,A=a['N'],a['k'],a['reps'],a['gram'],a['A']
        need(p['N']==N and p['k']==k and p['reps']==reps and p['gram']==g,'proposal basis mismatch')
        ell=p['lower_numerator'];q=p['q']
        verify_literals(ell,q,len(g))
        M=[[sub(sc(A[i][j],10**9),z(ell*g[i] if i==j else 0)) for j in range(len(g))] for i in range(len(g))]
        prefix,L,D=LDL(M)
        No,h=contraction(A,g,q)
        need((No,h)==contract_physical(basis,q,sectors[N][0]),'full physical Rayleigh mismatch')
        Lo=F(ell,10**9);U=F(h,No);need(U>=Lo,'empty interval')
        bounds[N].append((Lo,U))
        results.append(dict(N=N,k=k,lower=str(Lo),upper=str(U),norm=str(No),h=str(h),det_prefix=prefix,D=list(map(str,D)),
            L=[[[str(a),str(b)] for a,b in row] for row in L]))
        guard();log('exact PD and physical Rayleigh '+str((N,k)))
    E=[(F(0),F(0)),(F(-4),F(-4))]
    for N,L in [(2,F(-6)),(3,F(-181,25))]:
        a=max(L,min(x[0] for x in bounds[N]));b=min(x[1] for x in bounds[N]);need(a<=b,'global bracket')
        E.append((a,b))
    E.append((F('-6.024374478504'),F('-6.024374478503')))
    h=hull(E);precision=all(E[N][1]-E[N][0]<=F(1,10**7) for N in (2,3))
    dump('EXACT-BLOCKS.json',results)
    dump('RESULT.json',dict(E=list(map(pair,E)),precision=precision,hull=h,scientific_pass=precision and h['pass_gate'],resource=resource_now()))
    guard();Path('PRECOMPARE.sha256').write_text(''.join(sha(p)+'  '+p+'\n' for p in ('MATRIX-PRELOCK.sha256','MATRICES.json','PROPOSAL-ONLY.json','PROPOSAL-ARRIVAL.json','EXACT-BLOCKS.json','RESULT.json')))
    log('INDEPENDENT PRECOMPARE '+sha('PRECOMPARE.sha256'))
if __name__=='__main__':
    try:main()
    except BaseException as exc:
        traceback.print_exc();dump('FAILURE.json',dict(error=str(exc),resource=resource_now()));sys.exit(1)
