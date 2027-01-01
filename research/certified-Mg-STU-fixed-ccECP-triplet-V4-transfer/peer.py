"""Blind independent reverse suffix/analytic direct primitive, fixed rational interval proof."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from functools import lru_cache
from math import prod,lcm
import json,hashlib,time,sys,os,resource
from pathlib import Path
S=10**60;E=10**40;U=4000;Z=(0,0);START=int(Path("START_EPOCH.txt").read_text()); DUE=START+900 # 02:10:30 UTC; checked by outer launcher
def scratch():return sum(p.stat().st_size for d in Path(".").iterdir() if d.name!="INDEX" for p in ([d] if d.is_file() else d.rglob("*")) if p.is_file())
def guard():
    assert time.time()<DUE-5
    assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<512*1024
    assert scratch()<128*2**20
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def iv(x,s=S):x=F(x)*s;return floor(x),ceil(x)
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def scale(a,k): 
    k=F(k); x,y=a[0]*k,a[1]*k;return floor(min(x,y)),ceil(max(x,y))
def mul(a,b,s=S):
    z=[x*y for x in a for y in b];return min(z)//s,-(-max(z)//s)
def overlap(a,b):return max(a[0],b[0])<=min(a[1],b[1])
def contains(a,x): return F(a[0],S)<=x<=F(a[1],S)
@lru_cache(maxsize=20000)
def logratio(a,b):
    # Direct integer interval recurrence for atanh; exact 96 terms + geometric tail.
    a,b=F(a),F(b);assert 0<a<=b
    z=(b-a)/(b+a);assert z<=F(1,3)
    x=iv(z);x2=mul(x,x);p=x;t=Z
    for n in range(96):
        t=plus(t,scale(p,F(2,2*n+1)));p=mul(p,x2)
    tail=scale(p,F(2,193)/(1-z*z))
    return t[0],t[1]+max(0,tail[1])
@lru_cache(maxsize=100000)
def power(a,b,k):
    assert k!=0 and (a>0 or k>0)
    return (F(b)**k-F(a)**k)/k
def integral(p,a,b,offset=0):
    rat=F(0);lc=F(0)
    for i,c in enumerate(p):
        if not c:continue
        k=i+offset+1
        if k:rat+=c*power(a,b,k)
        else:lc+=c
    return rat,lc
def enclosure(r,l,a,b):
    return plus(iv(r),scale(logratio(a,b),l)) if l else iv(r)
def pol(q0,q1,r0,r1,a,b):
    # Pair product coefficients in x=4000r. Independent direct affine endpoints.
    m=F(q1-q0,b-a);n=F(r1-r0,b-a);c=q0-m*a;d=r0-n*a
    return c*d,c*n+d*m,m*n
def evalpoly(p,x):return p[0]+x*(p[1]+p[2]*x)
def pair(a,b):return tuple(sorted((a,b)))
def Rkey(p,q,k):p,q=sorted((p,q));return p,q,k
# Independent normalized-sphere polynomial integral in all six Cartesian components.
def Pmul(a,b):
    z=defaultdict(F)
    for x,c in a.items():
        for y,d in b.items():z[tuple(i+j for i,j in zip(x,y))]+=c*d
    return {k:v for k,v in z.items() if v}
def Psum(a,b):
    z=defaultdict(F,a)
    for k,v in b.items():z[k]+=v
    return {k:v for k,v in z.items() if v}
def Pscale(a,c):return {k:c*v for k,v in a.items() if c*v}
def mono(i):
    t=[0]*6;t[i]=1;return {tuple(t):F(1)}
ONE={(0,)*6:F(1)}
def df(n):return prod(range(n,0,-2))
@lru_cache(None)
def moment(exp):
    if any(x%2 for x in exp):return F(0)
    return F(prod(df(x-1) for x in exp),df(sum(exp)+1))
def sphere(poly):
    return sum((v*moment(k[:3])*moment(k[3:]) for k,v in poly.items()),F(0))
def angular_plan():
    z1,z2=mono(2),mono(5)
    c={}
    for j in range(3):c=Psum(c,Pmul(mono(j),mono(3+j)))
    c2=Pmul(c,c);c3=Pmul(c2,c);c4=Pmul(c2,c2)
    leg=[ONE,c,Pscale(Psum(Pscale(c2,3),Pscale(ONE,-1)),F(1,2)),
         Pscale(Psum(Pscale(c3,5),Pscale(c,-3)),F(1,2)),
         Pscale(Psum(Psum(Pscale(c4,35),Pscale(c2,-30)),Pscale(ONE,3)),F(1,8))]
    pd=Psum(Pmul(c,z2),Pscale(z1,F(-1,3)))
    rev=Psum(Pmul(c,z1),Pscale(z2,F(-1,3)))
    def sp(a,b):return [(a,b,z2,0,1),(b,a,Pscale(z1,-1),1,0)]
    basis=[sp(0,1),sp(2,4),sp(2,5),sp(3,4),sp(3,5),[(4,6,pd,1,2),(6,4,Pscale(rev,-1),2,1)]]
    assert sphere(Pmul(z2,z2))==F(1,3) and sphere(Pmul(pd,pd))==F(2,27)
    assert sphere(Pmul(z2,pd))==0 and sphere(Pmul(pd,rev))==0
    assert sphere(Pmul(Pmul(z2,pd),leg[1]))==F(2,27)
    assert sphere(Pmul(Pmul(z2,rev),leg[2]))==F(2,45)
    plan=[];gs=set();hs=set();rs=set()
    for i,b in enumerate(basis):
        for j,c0 in enumerate(basis[:i+1]):
            gg=defaultdict(F);hh=defaultdict(F);rr=defaultdict(F)
            for a,b0,p,l,m in b:
                for c,d,q,n,o in c0:
                    pq=Pmul(p,q);v=sphere(pq)
                    if v:
                        assert l==n and m==o
                        x,y=pair(a,c),pair(b0,d);gg[tuple(sorted((x,y)))]+=v
                        hh[(x+(l,),y)]+=v;hh[(y+(m,),x)]+=v
                    for k,pl in enumerate(leg):
                        v=sphere(Pmul(pq,pl))
                        if v:rr[Rkey(pair(a,c),pair(b0,d),k)]+=v
            gg={k:v for k,v in gg.items() if v};hh={k:v for k,v in hh.items() if v};rr={k:v for k,v in rr.items() if v}
            for x,y in gg:gs.update((x,y))
            for x,y in hh:hs.add(x);gs.add(y)
            rs.update(rr)
            plan.append((i,j,gg,hh,rr))
    assert (len(rs),len(gs),len(hs))==(43,13,13)
    return plan,sorted(gs),sorted(hs),sorted(rs)
# Separate directed 40-decimal Gaussian envelope via positive Taylor reciprocal, 60 terms.
@lru_cache(maxsize=50000)
def expminus(x):
    x=F(x);assert x>=0
    if x>=120:return (0,1) # e^120 > 10^40 since e^3>10 by four positive Taylor terms
    n=0
    while x>F(1,8):x/=2;n+=1
    xx=iv(x,E);t=z=(E,E)
    for k in range(1,61):t=scale(mul(t,xx,E),F(1,k));z=plus(z,t)
    tail=scale(mul(t,xx,E),F(1,61)/(1-x/F(62)))
    lo=E*E//(z[1]+tail[1]);hi=-(-E*E//z[0]);v=(lo,hi)
    for _ in range(n):v=mul(v,v,E)
    return v
def chunks_new():return [Z,hashlib.sha256(),[]]
def chunk_add(acc,i,v,last):
    acc[0]=plus(acc[0],v);acc[1].update(f'{i},{v[0]},{v[1]}\n'.encode())
    if i%100==0 or last:
        acc[2].append([i,*acc[0],acc[1].hexdigest()]);acc[0]=Z;acc[1]=hashlib.sha256()
def serial(bank):
    G,H,R,Hc,Rc,den=bank
    return dict(G=sorted(G.items()),H=sorted(H.items()),R=sorted(R.items()),Hchunks=sorted(Hc.items()),Rchunks=sorted(Rc.items()),normalization=den)
def compare_generic(bank,ref):
    G,H,R,*_=bank;ref=json.loads(Path(ref).read_text())
    refG={tuple(k):F(v) for k,v in ref['G']};refH={tuple(k):v for k,v in ref['H']}
    refR={(tuple(k[0]),tuple(k[1]),k[2]):v for k,v in ref['R']}
    assert G==refG and H.keys()==refH.keys() and R.keys()==refR.keys()
    assert all(overlap(v,refH[k]) for k,v in H.items())
    assert all(overlap(v,refR[k]) for k,v in R.items())
def oldkeys(gs,hs,rs):
    return [g for g in gs if max(g)<2],[h for h in hs if max(h[:2])<2],[r for r in rs if max(*r[0],*r[1])<2]
def oldkeys1(gs,hs,rs):
    a={2,4};return [g for g in gs if set(g)<=a],[h for h in hs if set(h[:2])<=a],[r for r in rs if set(r[0]+r[1])<=a]
def row_value(row,b):
    G,H,R,*_=b;i,j,gg,hh,rr=row
    gn=sum((w*G[x]*G[y] for (x,y),w in gg.items()),F(0))
    hn=Z
    for (x,y),w in hh.items():hn=plus(hn,scale(H[x],w*G[y]))
    for k,w in rr.items():hn=plus(hn,scale(R[k],w))
    return gn,hn
def matrix(plan,b):
    G,H,R,*_=b;g=[[F(0)]*6 for _ in range(6)];h=[[Z]*6 for _ in range(6)]
    for i,j,gg,hh,rr in plan:
        gn,hn=row_value((i,j,gg,hh,rr),b)
        g[i][j]=g[j][i]=gn;h[i][j]=h[j][i]=hn
    L=[[F(0)]*6 for _ in range(6)];piv=[]
    for i in range(6):
        d=g[i][i]-sum((L[i][k]**2*piv[k] for k in range(i)),F(0));assert d>0;piv.append(d)
        for j in range(i+1,6):L[j][i]=(g[j][i]-sum((L[j][k]*L[i][k]*piv[k] for k in range(i)),F(0)))/d
    return g,h,piv
# Independent actual STU Gaussian-only envelope; bare nuclear term integrated analytically.
def envelope_stu(nodes,pars):
    assert len(pars)==3
    def node(x):
        r=F(x,U);e=[expminus(a*r*r) for a,c in pars]
        return r,e,[scale(v,c) for (a,c),v in zip(pars,e)]
    old=node(nodes[0]);out=[]
    for i,x in enumerate(nodes[1:]):
        if i%100==0:guard()
        new=node(x);a,b=old[0],new[0];h=b-a;cell=[]
        for l,(alpha,c) in enumerate(pars):
            curvature=abs(c)*(4*alpha*alpha*b*b+2*alpha)*F(old[1][l][1],E)
            err=ceil(curvature*h*h*E/8)
            x,y=old[2][l],new[2][l]
            cell.append(((F(x[0]-err,E),F(y[0]-err,E)),(F(x[1]+err,E),F(y[1]+err,E))))
        out.append(cell);old=new
    return out
def packpoly(q0,q1,r0,r1,a,b):
    h=b-a;du=q1-q0;dv=r1-r0;u=q0*h-du*a;v=r0*h-dv*a
    return (u*v,u*dv+v*du,du*dv),h*h
def isumraw(xs):
    if not xs:return F(0)
    den=lcm(*(d for n,d in xs));return F(sum(n*(den//d) for n,d in xs),den)
def pterm(x,y):return x.numerator*y.numerator,x.denominator*y.denominator
def moment_raw(P,a,b,k):
    v,d=P;L=lcm(*(j+k+1 for j in range(3)))
    return F(sum(v[j]*(b**(j+k+1)-a**(j+k+1))*(L//(j+k+1)) for j in range(3)),d*L)
def inverse_raw(P,a,b,k):
    v,d=P;terms=[];log=F(0)
    if not a and any(v[j] and j-k-1<=-1 for j in range(3)):return None
    for j,x in enumerate(v):
        if not x:continue
        e=j-k
        if not e:log=F(x,d)
        else:
            t=power(a,b,e);terms.append((x*t.numerator,d*t.denominator))
    return isumraw(terms),log
def gaussian_cell(u0,u1,v0,v1,a,b,lo,hi):
    du=u1-u0;dv=v1-v0;P=(u0*v0,u0*dv+v0*du,du*dv);h=b-a
    cuts={F(0),F(1)}
    if u0*u1<0:cuts.add(F(-u0,du))
    if v0*v1<0:cuts.add(F(-v0,dv))
    cuts=sorted(cuts);z=Z
    for x,y in zip(cuts[:-1],cuts[1:]):
        mid=(x+y)/2;pos=(u0+du*mid)*(v0+dv*mid)>=0
        # Direct exact local primitive using cubic potential product, preserve signed subcell rounding.
        if x==0 and y==1:
            m=F(6*P[0]+3*P[1]+2*P[2],6);n=F(6*P[0]+4*P[1]+3*P[2],12)
        else:
            t=[y**j-x**j for j in range(1,5)]
            m=P[0]*t[0]+F(P[1],2)*t[1]+F(P[2],3)*t[2];n=F(P[0],2)*t[1]+F(P[1],3)*t[2]+F(P[2],4)*t[3]
        def val(A):return (A[0]*m+(A[1]-A[0])*n)*F(h,U)
        l,up=val(lo if pos else hi),val(hi if pos else lo);assert l<=up
        z=plus(z,(floor(l*S),ceil(up*S)))
    return z
def onebody_stu(q,r,l,nodes,env,den,Zn=F(2)):
    assert type(l)is int and 0<=l<=2 and Zn>0
    G=F(0);K=F(0);bounds=Z;chunks=chunks_new()
    for i,(a,b) in enumerate(zip(nodes,nodes[1:])):
        if i%100==0:guard()
        h=b-a;P=packpoly(q[i],q[i+1],r[i],r[i+1],a,b)
        G+=F(h*(2*q[i]*r[i]+q[i]*r[i+1]+q[i+1]*r[i]+2*q[i+1]*r[i+1]),6)
        K+=F((q[i+1]-q[i])*(r[i+1]-r[i])*U,2*h)
        # Direct nuclear moment P/x; exact origin for cell linear through zero, no fictitious finite potential.
        vr,vl=inverse_raw(P,a,b,0);nuc=scale(enclosure(vr,vl,a,b),-Zn)
        cen=Z
        if l:
            vr,vl=inverse_raw(P,a,b,1);cen=scale(enclosure(vr,vl,a,b),F(U*l*(l+1),2))
        pv=gaussian_cell(q[i],q[i+1],r[i],r[i+1],a,b,*env[i][l])
        v=plus(plus(nuc,cen),pv);bounds=plus(bounds,v);chunk_add(chunks,i+1,v,i+1==len(nodes)-1)
    return G/F(U*den),scale(plus(bounds,iv(K)),F(1,den)),chunks[2]
def pos_pack(P,a,b):
    v,d=P;L=60;pw=[b**j-a**j for j in range(1,6)]
    return tuple(sum(v[j]*pw[j+k]*(L//(j+k+1)) for j in range(3)) for k in range(3)),d*L
def inner_pack(P,a,k):
    v,d=P;L=lcm(k+1,k+2,k+3);t=tuple(v[j]*(L//(j+k+1)) for j in range(3));dd=d*L
    return (t,dd),-F(sum(t[j]*a**(j+k+1) for j in range(3)),dd)
def dot_raw(x,y):
    a,b=x;c,d=y
    return a[0]*c[0]+a[1]*c[1]+a[2]*c[2],b*d
def reverse_R_stu(nodes,profiles,keys,den):
    pairs=sorted(set(p for p,q,k in keys)|set(q for p,q,k in keys))
    pk=sorted(set((p,k) for p,q,k in keys)|set((q,k) for p,q,k in keys))
    suffix={x:Z for x in pk};tot={x:Z for x in keys};chunk={x:chunks_new() for x in keys}
    for i in range(len(nodes)-2,-1,-1):
        if i%100==0:guard()
        a,b=nodes[i],nodes[i+1]
        pols={p:packpoly(profiles[p[0]][i],profiles[p[0]][i+1],profiles[p[1]][i],profiles[p[1]][i+1],a,b) for p in pairs}
        pos={p:pos_pack(P,a,b) for p,P in pols.items()}
        outer={};inner={};C={};mom={}
        for p,k in pk:
            P=pols[p];inner[p,k],C[p,k]=inner_pack(P,a,k)
            if a:outer[p,k]=inverse_raw(P,a,b,k)
            else:assert C[p,k]==0;outer[p,k]=None
            mom[p,k]=moment_raw(P,a,b,k)
        # Independently integrate current inner shell against every later outer shell via suffix.
        for p,q,k in keys:
            key=(p,q,k);cp=C[p,k];cq=C[q,k]
            r=[dot_raw(inner[p,k],pos[q]),dot_raw(inner[q,k],pos[p])];logs=[]
            if a:
                x,y=outer[q,k];r.append(pterm(cp,x));logs.append(pterm(cp,y))
                x,y=outer[p,k];r.append(pterm(cq,x));logs.append(pterm(cq,y))
            v=enclosure(isumraw(r),isumraw(logs),a,b)
            v=plus(v,plus(scale(suffix[q,k],mom[p,k]),scale(suffix[p,k],mom[q,k])))
            tot[key]=plus(tot[key],v);chunk_add(chunk[key],i,v,i==0)
        if a:
            for p,k in pk:suffix[p,k]=plus(suffix[p,k],enclosure(*outer[p,k],a,b))
    return {key:scale(tot[key],F(1,U*prod(den[j] for p in key[:2] for j in p))) for key in keys},{k:v[2] for k,v in chunk.items()}
def bank_stu(nodes,profiles,gs,hs,rs,pars,cached=None,env=None):
    den=[max(map(abs,q)) for q in profiles];assert all(den)
    if env is None:env=envelope_stu(nodes,pars)
    G,H,RR,Hchunks,RC=[dict(x) for x in cached[:5]] if cached else ({},{},{},{},{})
    for a,b,l in hs:
        if (a,b,l) in H:continue
        g,h,ch=onebody_stu(profiles[a],profiles[b],l,nodes,env,den[a]*den[b]);G[a,b]=g;H[a,b,l]=h;Hchunks[a,b,l]=ch
    for a,b in gs:assert (a,b) in G
    R,Rchunks=reverse_R_stu(nodes,profiles,[k for k in rs if k not in RR],den)
    RR.update(R);RC.update(Rchunks)
    return G,H,RR,Hchunks,RC,den
def fixture_stu():
    nd=[0]
    for i in range(64):nd.append(nd[-1]+[5,10,40,160][i//16])
    q=[[0]+[((i+2)*(j+3)*100000003)%99999999999*(1 if (i+j)%11 else -1) for i in range(1,64)]+[0] for j in range(7)]
    return nd,q,[(F(2,3),F(4,7)),(F(7,9),F(3,8)),(F(6,5),F(-7,11))]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def gitblob(p):
    b=Path(p).read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def source_pars():
    lines=Path('DESIGN/inputs/STU.table.dat').read_text().splitlines();i=lines.index('Mg nelec 10')
    rows=[r.split() for r in lines[i+1:i+9]]
    assert rows==[['Mg','ul'],['2','1.000000000','0.000000000'],['Mg','S'],['2','1.732000000','14.676000000'],['Mg','P'],['2','1.115000000','5.175700000'],['Mg','D'],['2','1.203000000','-1.816000000']]
    assert lines[i+9].startswith('Al nelec')
    return [(F(rows[j][1]),F(rows[j][2])) for j in (3,5,7)]
def auth():
    assert sha('OPT-DESIGN/DESIGN.md')=='d19b8947927f8691c580aa06c50fdb93962af81750aae85bd67c146393a97371' and sha('OPT-DESIGN/FINAL.sha256')=='4e0583a409de131767d0b60920e42457e6db5c0ed95956a88708520dc569d5bf'
    assert sha('DESIGN/DESIGN.md')=='b24d15241596a5545c2a092ec9db686f1987c104c0baa975c48dd5c06a586c8d'
    assert sha('DESIGN/FINAL.sha256')=='a03d42740fa2165003f29314968c3de603486835f809bc799904ebf3d26d61ba'
    assert gitblob('CLAIM.md')=='d85720092115e0498500697253053f63851a4d29' and Path('CLAIM.md').read_bytes()==Path('LIVE-CLAIM.md').read_bytes()
    assert sha('CLAIM-AUDIT.json')=='710546aa0e719e325b169422f39c79f20424d3e9bfddae736712bc11291afda1'
    assert gitblob('ACTUAL-SOURCE.json')=='fb2d51bd43d0813b9c10323f6a5abf28a9acf169'
    assert Path('ACTUAL-SOURCE.json').read_bytes()==Path('DESIGN/inputs/official-live.json').read_bytes()==Path('DESIGN/inputs/official-archived.json').read_bytes()
    assert gitblob('DESIGN/inputs/STU.table.dat')=='fca7b61d3b5876fd7e3b7f95aee7c6765ed2a157'
    for h,h2,n in (l.split() for l in Path('DESIGN/inputs/SOURCE-GIT-VERIFY.txt').read_text().splitlines()):assert h==h2==gitblob('DESIGN/inputs/'+n)
    src=json.load(open('ACTUAL-SOURCE.json'));p=src['params'];assert src['instance_id']=='Atom/Mg_q0_s0_none_stu' and src['n_electrons']==2 and p['Z']==12 and p['core_electrons']==10 and p['N_up']==p['N_dn']==1 and 'core-polarization term omitted' in p['variant']
    assert source_pars()==[(F('1.732'),F('14.676')),(F('1.115'),F('5.1757')),(F('1.203'),F('-1.816'))]
    assert sha('DONOR/evidence.tar.zst')=='06bd7600d3f9ba2def343429e8993cc3bde20f91490c3756509feaba700db1d7'
    assert gitblob('DONOR/STU-parent-source.json')=='75c337f6a66645c07f813d7ca45132cf4dfcb94c'
    assert sha('DESIGN/inputs/PROPOSAL.sha256')=='d64c854ed7f6d2f54795a8c4429aad40d1cd478178a974c8477cb4e3a5a460ea'
    for h,n in (l.split() for l in Path('DESIGN/inputs/PROPOSAL.sha256').read_text().splitlines()):assert sha('DESIGN/inputs/'+n)==h
def ints(x):
    assert type(x)is list
    out=[]
    for v in x:
        assert type(v) in (str,int);n=int(v);assert str(n)==str(v);out.append(n)
    assert len(out)==6201 and out[0]==out[-1]==0 and max(map(abs,out))>0
    return out
def mesh():
    nd=[0]
    while nd[-1]<160000:
        x=nd[-1];nd.append(x+(5 if x<16000 else 10 if x<32000 else 40 if x<64000 else 160))
    assert len(nd)==6201 and nd[-1]==160000
    return nd
def generic():
    auth();plan,gs,hs,rs=angular_plan()
    for k in range(5):
        r,ch=reverse_R_stu([0,1],[[0,1]],[((0,0),(0,0),k)],[1]);assert contains(r[((0,0),(0,0),k)],F(2,5*(k+3)*U))
    assert expminus(0)==(E,E) and expminus(120)==(0,1)
    lo,hi=logratio(F(1),F(2));assert F(693147180559945309417,10**21)<F(lo,S)<F(hi,S)<F(693147180559945309418,10**21)
    nd=[0,4];q=[0,4];r=[0,8];p=[(F(0),F(1)),(F(0),F(2)),(F(0),F(-3))]
    env=envelope_stu(nd,p);g,h,ch=onebody_stu(q,r,2,nd,env,1)
    ex=F(4*U+8*U*3-32)-F(128,U);assert g==F(128,3*U) and contains(h,ex)
    gn,hn,_=onebody_stu(q,[0,-8],2,nd,env,1);assert gn==-g and hn==(-h[1],-h[0])
    for cc in (0,3):
        wrong=envelope_stu(nd,[(0,1),(0,2),(0,cc)]);assert not contains(onebody_stu(q,r,2,nd,wrong,1)[1],ex)
    assert not contains(onebody_stu(q,r,2,nd,env,1,Zn=F(1))[1],ex)
    assert ex-8*U*3!=ex
    # Generic malformed profile/l and exact negative Gaussian/nuclear term omissions; no donor data.
    good=[0]+['5']*6199+[0];assert ints(good)[1]==5
    for bad in (True,1.0,'01','+1','-0',None):
        v=list(good);v[1]=bad
        try:ints(v)
        except (AssertionError,ValueError,TypeError):pass
        else:raise ValueError('malformed profile admitted')
    for bad in (True,-1,3):
        try:onebody_stu(q,r,bad,nd,env,1)
        except AssertionError:pass
        else:raise ValueError('malformed l admitted')
    # Generic stored identical old0 and full raw coefficient comparison via independent reverse-suffix intervals.
    nd,q,p=fixture_stu();st=time.perf_counter();env=envelope_stu(nd,p);ob=bank_stu(nd,q[:2],*oldkeys(gs,hs,rs),p,env=env)
    b=bank_stu(nd,q,gs,hs,rs,p,cached=ob,env=env);dt=time.perf_counter()-st
    compare_generic(ob,'OPT-DESIGN/V4-GENERIC-64-OLD0.json');compare_generic(b,'OPT-DESIGN/V4-GENERIC-64-FULL.json')
    # Extra index1 subset regression extracted, no target arithmetic.
    ix=oldkeys1(gs,hs,rs)
    b1=({k:b[0][k] for k in ix[0]},{k:b[1][k] for k in ix[1]},{k:b[2][k] for k in ix[2]},None,None,None)
    compare_generic(b1,'OPT-DESIGN/V4-GENERIC-64-OLD1.json')
    raw=json.dumps(dict(all=serial(b),old=serial(ob)),default=str)
    Path('GENERIC-ROWS.json').write_text(raw)
    forecast=time.time()-START+4*6200/64*dt+180;ev=scratch()+4*6200/64*len(raw)+16*2**20
    ok=dt<=1.25 and 1-dt/1.794884204864502>=.28 and forecast<850 and ev<112*2**20
    data={'status':'PASS' if ok else 'CAPACITY NONWIN','combined_seconds':dt,'forecast':forecast,'evidence_forecast':ev,'reduction':1-dt/1.794884204864502,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'generic_scope':'all43R13G13H and both subsets exact G, interval overlaps; independent reverse suffix hashes differ by design; no physical target'}
    Path('ACTUAL-ADMISSION.json').write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
    print(json.dumps(data),flush=True)
def write_target(name,raw):
    p=Path(name);assert not p.exists()
    guard();assert scratch()+len(raw.encode())<128*2**20
    p.write_text(raw);guard()
def target():
    import subprocess
    auth();assert os.sched_getaffinity(0)=={7}
    qauth=json.load(open('INDEPENDENT-PRELOCK-PASS.json'));assert qauth['status']=='PASS' and qauth['prelock_sha256']==sha('PRELOCK.sha256')
    ad=json.load(open('ACTUAL-ADMISSION.json'));assert ad['status']=='PASS' and time.time()-START+4*6200/64*ad['combined_seconds']+180<850
    R=Path('DONOR/RESTORE');R.mkdir()
    subprocess.run(['tar','--zstd','-xf','DONOR/evidence.tar.zst','-C',str(R)],check=True)
    assert sha(R/'FINAL.sha256')=='d9c9bf6a5e049ba70c0cc287af5f1050e6626433617aa1c963ee4ae77577d56a'
    subprocess.run(['sha256sum','-c','FINAL.sha256'],cwd=R,check=True,stdout=subprocess.DEVNULL)
    p=R/'RADIAL-PROFILES.json';assert sha(p)=='ec8dd76021d19942390cdeac5a36f4a72b4ee293dd8995978db78fe30eccd50a'
    r=json.load(open(p));nd=mesh();assert r['nodes']==nd and r['order']==['old-s','old-p','s0','s2','p1','p2','d']
    q= [ints(x) for x in r['raw_integer_profiles']];assert len(q)==7 and r['normmax']==[max(map(abs,x)) for x in q]
    assert q[6]==[round(F(5*j*v,20000+j)) for j,v in zip(nd,q[4])]
    s=ints(json.load(open('DONOR/STU-parent-source.json'))['q']);pp=[v*x//U for v,x in zip(s,nd)]
    assert q[0]==s and q[1]==pp
    assert gitblob(R/'inputs/sources/old-physical-p.json')=='6e94ddf02633d9dcca53085d4f1e8adbad7fc5fc' and ints(json.load(open(R/'inputs/sources/old-physical-p.json')))==pp
    pars=source_pars();plan,gs,hs,rs=angular_plan();env=envelope_stu(nd,pars);ob=bank_stu(nd,q[:2],*oldkeys(gs,hs,rs),pars,env=env)
    write_target('OLD-PARENT-RAW.json',json.dumps(serial(ob),default=str))
    row=next(x for x in plan if x[:2]==(0,0));pn,ph=row_value(row,ob);ns,np=ob[0][0,0],ob[0][1,1]
    assert pn==F(2,3)*ns*np>0
    es=scale(ob[1][0,0,0],1/ns);ep=scale(ob[1][1,1,1],1/np);direct=scale(ob[2][Rkey((0,0),(1,1),0)],1/(ns*np));ex=scale(ob[2][Rkey((0,1),(0,1),1)],1/(3*ns*np));pv=scale(ph,1/pn)
    assert F(es[0],S)<=F('-.530147456748') and F(ep[0],S)<=F('-.363110382179') and 0<direct[1] and F(direct[1],S)**2<=F('.280531927809')*F('.206756837363')
    assert overlap(ex,(floor(F('.047681690721')*S),ceil(F('.047749923866')*S))) and F(pv[1],S)<=F('-.700103705541')
    write_target('OLD-PARENT.json',json.dumps(dict(E=pv,norm=str(pn),onebody_s=es,onebody_p=ep,J=direct,K=ex,pass_=True)))
    print('OLD PARENT sealed',sha('OLD-PARENT.json'),flush=True)
    b=bank_stu(nd,q,gs,hs,rs,pars,cached=ob,env=env)
    for i in range(3):
        for k,v in ob[i].items():assert b[i][k]==v
    g,h,piv=matrix(plan,b)
    Q=json.load(open('DESIGN/inputs/Q.json'));xi=Q['q'];assert Q['denominator']==10**24 and all(type(v)is int for v in xi) and len(xi)==6 and max(map(abs,xi))==10**24 and next(v for v in xi if v)>0
    # Exact basis normalization, fixed coefficient vector only; denominator cancels.
    u=[F(v,10**24) for v in xi];N=sum(u[i]*u[j]*g[i][j] for i in range(6) for j in range(6));assert N>0
    E0=Z
    for i in range(6):
        for j in range(6):E0=plus(E0,scale(h[i][j],u[i]*u[j]))
    EE=scale(E0,1/N);Uhi=F(ceil(F(EE[1],10**48)),10**12);Llo=F(floor(F(EE[0],10**48)),10**12)
    result=dict(G=g,H=h,pivots=piv,rows=serial(b),q=xi,norm=N,trial_interval=[Llo,Uhi],parent_interval=[F(v,S) for v in pv],incremental_gain_lower=F(pv[0],S)-Uhi,old_archived_U=F('-.700103705541'),primary=Uhi<=F('-.710000'),secondary=F('-.700103705541')-Uhi>=F('.005'),nonP_separation_lower=F('-.699969')-Uhi,gap_upper=Uhi-F('-.915104'),resource={'elapsed':time.time()-START,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scratch':scratch()})
    write_target('RESULT.json',json.dumps(result,default=str,sort_keys=True,indent=2)+'\n');guard()
if __name__=='__main__':
    assert os.sched_getaffinity(0)=={7} and resource.getrlimit(resource.RLIMIT_AS)[0]<=512*2**20
    if sys.argv[1]=='generic':generic()
    elif sys.argv[1]=='target':target()
    else:raise ValueError('mode')
