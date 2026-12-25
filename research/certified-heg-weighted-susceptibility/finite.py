from fractions import Fraction as F
from math import isqrt
from itertools import product,combinations,combinations_with_replacement
from functools import lru_cache
from pathlib import Path
import hashlib,json
BASE=Path('.')
def at(x,n):
    a=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1)
    return min(a,b),max(a,b)
a,b=at(F(1,5),32);c,d=at(F(1,239),16);pl,ph=16*a-4*d,16*b-4*c
def up(x,S=10**12):return F(-((-x.numerator*S)//x.denominator),S)
def down(x,S=10**12):return F(x.numerator*S//x.denominator,S)
def su(x,S=10**12):
    assert x>=0;n=isqrt(x.numerator*S*S//x.denominator)
    return F(n if F(n*n,S*S)==x else n+1,S)
def sl(x,S=10**12):
    assert x>=0;return F(isqrt(x.numerator*S*S//x.denominator),S)
def cb(x,S=10**14):
    l,h=0,1
    while F(h,S)**3<=x:h*=2
    while h-l>1:
        m=(l+h)//2
        if F(m,S)**3<=x:l=m
        else:h=m
    return F(l,S),F(h,S)
def norm2(x):return sum(i*i for i in x)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
@lru_cache(None)
def geom(dim,N):
    n=N//2;assert N%2==0
    if dim==3:
        Llo=cb(4*pl*N/3)[0];Lhi=cb(4*ph*N/3)[1];slo=2*pl*pl/Lhi**2;shi=2*ph*ph/Llo**2
    else:slo=2*pl/N;shi=2*ph/N
    box=12;vs=sorted(product(range(-box,box+1),repeat=dim),key=lambda x:(norm2(x),x))
    u=[norm2(x)for x in vs];assert u[N-1]<(box+1)**2 and u[n]>u[n-1]
    p=set(vs[:n]);f=u[n-1];assert all(norm2(x)<=f for x in p)
    s=sorted(u+u);assert s[N-1]==f and s[N]>f and s[2*N-1]<(box+1)**2
    # Total and separate spin Pauli excitation curvature per TOTAL particle normalization.
    C=min(slo*N*(sum(s[N:N+m])-sum(s[N-m:N]))/(m*m)for m in range(1,N+1))
    Cs=min(slo*N*(sum(u[n:n+m])-sum(u[n-m:n]))/(m*m)for m in range(1,n+1))
    assert C>0 and Cs>0
    return p,f,slo,shi,C,Cs
@lru_cache(None)
def wave(dim,N,m):
    p,f,slo,shi,C,Cs=geom(dim,N)
    vals=[];gaps=[];noPP=True
    for sign in (1,-1):
        q=[(v,add(v,tuple(sign*x for x in m)))for v in p]
        c=[(v,w)for v,w in q if w not in p]
        noPP=noPP and len(c)==len(p)
        z=[norm2(w)-norm2(v)for v,w in c]
        assert z and min(z)>0
        vals.append(F(2,N)*sum(F(1,k)for k in z)/slo)
        gaps.append((len(c),min(norm2(w)-f for v,w in c)*slo))
    assert vals[0]==vals[1] and gaps[0]==gaps[1]
    rank=F(2*gaps[0][0],N)
    d2=slo*norm2(m)/4-shi*f # κ²/8 minus εF with ε=scale*m²
    return vals[0],rank,gaps[0][1],noPP,d2
def caps(dim,N,e,m):
    p,f,slo,shi,C,Cs=geom(dim,N);lam,R,gap,noPP,d2=wave(dim,N,m)
    u=min(F(1),su(e/C));uj=min(F(1),su(2*e/Cs))
    diag=u if noPP else 2*u
    if noPP and d2>0:diag=min(diag,su(e/d2)+su(e/d2+F(1,N)))
    frac=min(u,e/gap)
    old=min(F(1),(diag+su(R*frac)+su(R*frac+R/N))**2)
    v=min(R*frac,lam*e)
    individual=min(old,(diag+su(v)+su(v+R/N))**2)
    jdiag=uj if noPP else 2*uj
    if noPP and d2>0:jdiag=min(jdiag,su(e/d2)+su(e/d2+F(2,N)))
    jv=min(R*uj,R*e/gap,lam*e)
    joint=min(F(1),(jdiag+su(jv)+su(jv+2*R/N))**2)
    return dict(lam=str(up(lam)),rank=str(R),curv=str(down(C)),separate_curv=str(down(Cs)),oldkin=str(up(old)),single=str(up(individual)),joint=str(up(joint)),spin_upper=str(up(min(individual,joint))))
# Finite all-q exact λ maximum by cubic/square permutation and sign symmetry
@lru_cache(None)
def lam_uniform(dim,N):
    p,f,slo,shi,C,Cs=geom(dim,N);assert f>0
    top=16*f;M=isqrt(top)
    best=F(0);arg=None
    for m in combinations_with_replacement(range(M+1),dim):
        if not 0<norm2(m)<=top:continue
        val=wave(dim,N,m)[0]
        if val>best:best=val;arg=m
    high=1/(8*f*slo) # |m|>4√f implies Δ>=scale*m²/2
    print('finite all-q susceptibility maximum',dim,N,float(best),arg,'tail',float(high))
    return max(best,high)
def uncaps(dim,N,e):
    p,f,slo,shi,C,Cs=geom(dim,N);u=min(F(1),su(e/C));uj=min(F(1),su(2*e/Cs))
    v=min(u,lam_uniform(dim,N)*e);jv=min(uj,lam_uniform(dim,N)*e)
    old=min(F(1),(2*u+su(u)+su(u+F(1,N)))**2)
    B=min(old,(2*u+su(v)+su(v+F(1,N)))**2)
    J=min(F(1),(2*uj+su(jv)+su(jv+F(2,N)))**2)
    return str(up(old)),str(up(B)),str(up(J))
anchors={"HEG2D/square_18_P_9_9_1":F("-55851/125000"),"HEG2D/square_26_P_13_13_1":F("-204639/500000"),"HEG2D/square_42_P_21_21_1":F("-27277/62500"),"HEG3D/sc_114_P_57_57_1":F("257957/500000"),"HEG3D/sc_14_P_7_7_1":F("507549/1000000"),"HEG3D/sc_162_P_81_81_1":F("47843/100000"),"HEG3D/sc_246_P_123_123_1":F("101777/200000"),"HEG3D/sc_38_P_19_19_1":F("227367/500000"),"HEG3D/sc_54_P_27_27_1":F("229691/500000"),"HEG3D/sc_66_P_33_33_1":F("486019/1000000")}
def chord_slack(dim,N,e,r,j):
    if r>=1:return e
    anchor=j.rsplit('_',1)[0]+'_1';assert anchor in anchors
    p,f,slo,shi,C,Cs=geom(dim,N)
    K_hi=shi*2*sum(norm2(v)for v in p)/N
    pot=F(9,10)if dim==3 else F(8749,7875)
    # Prior e upper is Uscaled+pot*r−Tfill upper. Exact interpolation operator gives sharper e.
    b=(e+r*(K_hi-pot-anchors[anchor]))/(1-r)
    assert b>=0
    return min(e,b)
# Certified previous energies and charge caps from frozen audited predecessor receipts.
P=BASE/'qmbl_heg_charge_constraints';prior=json.load(open(P/'finite_results.json'))
ud={a['id']:a for a in prior['uniform']}
cid={a['id']:a for name in ('qmbl_sc_cid38_54/propagated.json','qmbl_sc_cid66_114/propagated.json')for a in json.load(open(name))}
raw_manifest=json.load(open(P/'finite_source_manifest.json'))
for x in raw_manifest:
    b=(P/'finite_source'/x['file']).read_bytes();sha=hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest();assert sha==x['sha']==x['current']
    a=json.loads(b,parse_float=F);assert a['instance_id']==x['id'] and a['lattice']=='sc' and a['boundary']=='P' and a['params']['twist']=='Gamma' and a['params']['N_up']==a['params']['N_dn']==a['n_sites']//2
    assert ud[x['id']]['sha']==sha
R=[];U=[]
for x in prior['rows']:
    j=x['id'];N=x['N'];m=tuple(x['m']);r=F(x['rs']);q=ud[j];e=F(q['deltaT_scaled_upper']);old=F(x['best'])
    if j in cid:
        c=cid[j];assert c['source_sha']==x['sha']
        e=min(e,F(c['deltaT_scaled_upper']))
        prev=next(v for v in c['charge_updates']if tuple(v['m'])==m)
        assert F(prev['prior'])==old;old=F(prev['upper'])
    before=caps(3,N,e,m);e0=e;e=chord_slack(3,N,e,r,j);a=caps(3,N,e,m)
    a.update(prior_slack=str(e0),weighted_only=str(min(old,F(before['single']),F(before['joint']))))
    # Keep old current charge cap as additional min; joint implies separate spin, but no new Fourier claimed.
    a.update(id=j,sha=x['sha'],dim=3,N=N,rs=str(r),m=m,slack=str(e),prior_charge=str(old),charge=str(min(old,F(a['single']),F(a['joint']))))
    R.append(a)
for j,q in ud.items():
    e=F(q['deltaT_scaled_upper']);N=q['N']
    if j in cid:e=min(e,F(cid[j]['deltaT_scaled_upper']))
    e0=e;e=chord_slack(3,N,e,F(q['rs']),j);a,b,c=uncaps(3,N,e);a0,b0,c0=uncaps(3,N,e0);U.append(dict(id=j,N=N,rs=q['rs'],dim=3,slack=str(e),old_uniform=a0,new_individual=b,joint=c,weighted_only=b0,prior_slack=str(e0)))
# 2D actual already independently audited 10 CID trial rows.
P=BASE/'qmbl_heg2d_cid';src={a['id']:a for a in json.load(open(P/'source_manifest.json'))}
for x in json.load(open(P/'results.json')):
    j=x['id'];s=src[j];raw=(P/'official'/s['file']).read_bytes();sha=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest();assert sha==s['sha']==s['current']==x['source_sha']
    a=json.loads(raw,parse_float=F);N=a['n_sites'];r=a['params']['rs'];assert a['instance_id']==j and a['lattice']=='square'and a['boundary']=='P'and a['params']['twist']=='Gamma'and a['params']['N_up']==a['params']['N_dn']==N//2
    e0=F(x['scaled_kinetic_excess_upper']);e=chord_slack(2,N,e0,r,j)
    for y in x['charge']:
        m=tuple(y['m']);old=F(y['upper']);before=caps(2,N,e0,m);a=caps(2,N,e,m)
        a.update(prior_slack=str(e0),weighted_only=str(min(old,F(before['single']),F(before['joint']))))
        a.update(id=j,sha=sha,dim=2,N=N,rs=str(r),m=m,slack=str(e),prior_charge=str(old),charge=str(min(old,F(a['single']),F(a['joint']))));R.append(a)
    a,b,c=uncaps(2,N,e);a0,b0,c0=uncaps(2,N,e0);U.append(dict(id=j,N=N,rs=str(r),dim=2,slack=str(e),old_uniform=a0,new_individual=b,joint=c,weighted_only=b0,prior_slack=str(e0)))
for d in (2,3):
    a=[x for x in R if x['dim']==d];b=[x for x in U if x['dim']==d]
    print('DIM',d,'rows',len(a),'charge strict',sum(F(x['charge'])<F(x['prior_charge'])for x in a),'spin strict old kinetic',sum(F(x['spin_upper'])<F(x['oldkin'])for x in a),'joint nontrivial',sum(F(x['joint'])<1 for x in a),'uniform wins',sum(F(x['new_individual'])<F(x['old_uniform'])for x in b))
    for x in a:
        if x['rs'] in ('1/10','1/5','1/2') and F(x['charge'])<F(x['prior_charge']) and x['m'][0] in (2,3):print(x['id'],x['m'],'old',float(F(x['prior_charge'])),'new',float(F(x['charge'])),'joint',float(F(x['joint'])))
print('all finite exact arithmetic PASS')
print('RESULT_COUNTS',[(d,sum(F(x['weighted_only'])<F(x['prior_charge'])for x in R if x['dim']==d),sum(F(x['charge'])<F(x['weighted_only'])for x in R if x['dim']==d),sum(F(x['slack'])<F(x['prior_slack']) for x in U if x['dim']==d)) for d in (2,3)])
import sys
if '--json'in sys.argv:
 import gzip,base64
 data=(json.dumps(dict(rows=R,uniform=U),separators=(',',':'))+'\n').encode();z=gzip.compress(data,mtime=0)
 print('RESULTGZIP',hashlib.sha256(z).hexdigest(),base64.b64encode(z).decode())
