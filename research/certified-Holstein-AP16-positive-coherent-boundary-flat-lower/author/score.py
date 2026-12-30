from fractions import Fraction as F
from pathlib import Path
from math import lcm,isqrt
import hashlib,json
def read(n):return Path(n).read_bytes()
def sha(n):return hashlib.sha256(read(n)).hexdigest()
h,n=Path('CANDIDATE.sha256').read_text().split();assert n=='q.tsv' and sha(n)==h
src=read('source-AP16.json');assert hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest()=='54f057a69cddb4f83335aaa892a93ed674f05012'
p=json.loads(src);assert p['instance_id']=='Holstein/chain_16_A_f8_w1_g1.5' and p['n_sites']==16 and p['boundary']=='A' and p['params']==dict(t=1,w=1,g=1.5,spinless=True,N=8)
N=16;FULL=(1<<N)-1
def rotate(s,i):return ((s<<i)&FULL)|(s>>(N-i))
def reflect(s):return sum(((s>>i)&1)<<(N-1-i) for i in range(N))
def orbit(s):return {v for i in range(N) for z in (s,reflect(s)) for u in (rotate(z,i),) for v in (u,u^FULL)}
reps={};masks={}
for s in range(1<<N):
    if s.bit_count()!=8 or s in masks:continue
    o=orbit(s);assert s==min(o) and all(v.bit_count()==8 for v in o)
    reps[s]=len(o)
    for v in o:assert v not in masks;masks[v]=s
assert len(masks)==12870 and len(reps)==257
q=dict(tuple(map(int,r.split())) for r in Path('q.tsv').read_text().splitlines())
assert q.keys()==reps.keys() and max(q.values())==10**12 and min(q.values())>0
native=dict((int(r.split()[0]),F(float(r.split()[1]))) for r in Path('native.tsv').read_text().splitlines())
for s,v in q.items():
    x=native[s]*10**12;assert v==(2*x.numerator+x.denominator)//(2*x.denominator)
rr=sorted(reps);idx={s:i for i,s in enumerate(rr)}
def edges(s):
    r=[]
    for i in range(N):
        j=(i+1)%N
        if not ((s>>i)^(s>>j))&1:r.append(None);continue
        n=sum((s>>k)&1 for k in range(min(i,j)+1,max(i,j)))
        assert (-1)**n*(-1 if (i,j)==(15,0) else 1)==1
        r.append(masks[s^(1<<i)^(1<<j)])
    return r
assert sum(sum(t is not None for t in edges(s)) for s in masks)==109824
expected=''.join('\t'.join(map(str,[s,reps[s]]+[idx[t] if t is not None else -1 for t in edges(s)]))+'\n' for s in rr)
assert expected==Path('graph.tsv').read_text()
a=F(3,67);bl=4*sum((a**(2*j+1)/F(2*j+1) for j in range(12)),F(0));bu=bl+4*a**25/(25*(1-a*a));assert 0<bl<bu<F(1,4)
ks=list(range(-8,9));u=[bu*(1-F(k,8))+F(13,16)*F(k,8)-F(1,4)*F(k,8)**2 for k in ks]
B=10**40;z=isqrt(32*B*B//35);sl=F(z,B);su=F(z+1,B);assert sl*sl<=F(32,35)<su*su
p=[];pl=[]
for j in range(-16,17):
    m,odd=divmod(j,2);r=F(35,32)**(-m)
    l,u0=(r*sl,r*su) if odd else (r,r)
    assert l*l<=F(35,32)**(-j)<=u0*u0 and l>0
    pl.append(l);p.append(u0)
g=[[F(1,32)*(F(k+l,8)-F(k*l,32)) for l in ks] for k in ks]
gf=[z for row in g for z in row]
from curvature import h,d,vs,cells
assert sha('curvature.json')==hashlib.sha256(Path('../ap16_coherent_boundarysafe_design/curvature.json').read_bytes()).hexdigest()
r=[[F(-1,32)*(d(F(k,8))*h(F(l,8))+d(F(l,8))*h(F(k,8)))+vs[k,l] for l in ks] for k in ks]
proposed=Path('proposal-pairs.tsv').read_text()
assert proposed==''.join(f'{k}\t{l}\t{float(r[i][j]):.17g}\n' for i,k in enumerate(ks) for j,l in enumerate(ks))
rf=[z for row in r for z in row]
M=lcm(*(x.denominator for x in u+p+gf+rf))
ui=[int(x*M) for x in u];pi=[int(x*M) for x in p];assert all(F(z,M)==t for z,t in zip(ui+pi,u+p))
gi=[[int(z*M) for z in row] for row in g]
assert all(F(z,M)==t for z,t in zip([z for row in gi for z in row],gf))
ri=[[int(z*M) for z in row] for row in r]
assert all(F(z,M)==t for z,t in zip([z for row in ri for z in row],rf))
Path('weights.json').write_text(json.dumps(dict(beta_lower=str(bl),beta_upper=str(bu),M=str(M),M_bits=M.bit_length(),unary=list(map(str,ui)),edge=list(map(str,pi)),corr=[[str(z) for z in row] for row in gi],boundarysafe=[[str(z) for z in row] for row in ri],sqrt_B=str(B),sqrt_z=str(z),sqrt_lower=str(sl),sqrt_upper=str(su),edge_lower=list(map(str,pl)),edge_upper=list(map(str,p)),interpolation_penalty='1/64'),indent=2)+'\n')
# exact max-plus dynamic program with lexicographically smallest maximizing tuple.
rows=[];globalmax=None;globals=None;globalpath=None
for s in rr:
    es=edges(s);U=[x*q[s] for x in ui]
    P=[[[q[s]*((1 if t is None else -1)*gi[l][k]+ri[l][k])+(0 if t is None else q[t]*pi[l+k]) for k in range(17)] for l in range(17)] for t in es]
    best=None;bp=None
    for k0 in range(17):
        v={k0:(U[k0],(k0,))}
        for i in range(1,N):
            nv={}
            for k in range(17):
                z,path=min(((a+P[i-1][l][k],path) for l,(a,path) in v.items()),key=lambda z:(-z[0],z[1]))
                nv[k]=(z+U[k],path+(k,))
            v=nv
        z,path=min(((a+P[N-1][l][k0],path) for l,(a,path) in v.items()),key=lambda z:(-z[0],z[1]))
        if best is None or z>best or (z==best and path<bp):best,bp=z,path
    assert best==sum(U[k] for k in bp)+sum(P[i][bp[i]][bp[(i+1)%N]] for i in range(N))
    val=F(best,M*q[s]);rows.append((s,best,str(val),*map(lambda x:x-8,bp)))
    if globalmax is None or val>globalmax:globalmax,globals,globalpath=val,s,bp
Path('rows.tsv').write_text(''.join('\t'.join(map(str,row))+'\n' for row in rows))
rho=globalmax+F(1,64);l=-9-rho;out=F((l*10**6)//1,10**6)
assert out<=l<out+F(1,10**6)
result=dict(candidate_sha256=h,raw_masks=len(masks),reps=len(reps),directed_edges=109824,rep_corr_bonds=len(reps)*N,full_corr_bonds=len(masks)*N,grid_max=str(globalmax),grid_max_display=float(globalmax),global_s=globals,global_k=[k-8 for k in globalpath],rho=str(rho),rho_display=float(rho),exact_lower=str(l),outward_lower=str(out),outward_display=float(out),material=out>=F('-23.4'),secondary=out>F('-23.428630'),prior_lower='-23.428630',no_spectral_pole=True,full_infinite=True)
Path('result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
