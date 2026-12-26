"""Independent site-major CAR/oscillator recurrence checker for full displaced HH trial.
Reads frozen witness JSON, compares corrected exact-string result and original source bounds.
"""
import json,hashlib,base64,zlib,struct,math
from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict
def run_independent(obj,expected):
    L,K=obj["L"],obj["K"];raw=zlib.decompress(base64.b64decode(obj["armor"],validate=True));assert hashlib.sha256(raw).hexdigest()==obj["sha"]
    a=struct.unpack("<"+"i"*(len(raw)//4),raw);assert len(a)==obj["n"]==expected["dimension"]
    # Same documented coefficient order, different physical CAR convention: interleaved site-major.
    occ=[(u,d)for u in combinations(range(L),L//2)for d in combinations(range(L),L//2)]
    E=[sum(1<<(2*i) for i in u)+sum(1<<(2*i+1)for i in d)for u,d in occ]
    # Spin-major basis vector relation to site-major: crossing down_i past up_j for i<j.
    signs=[(-1)**sum(i<j for i in d for j in u)for u,d in occ]
    Q={e:i for i,e in enumerate(E)}
    assert len(Q)==len(E)and all(sum((e>>(2*i))&1 for i in range(L))==L//2 and sum((e>>(2*i+1))&1 for i in range(L))==L//2 for e in E)
    # Independent lexicographic phonon enumeration (Cartesian product filtered by total cutoff).
    P=[p for p in product(range(K+1),repeat=L)if sum(p)<=K];I={x:i for i,x in enumerate(P)};M=len(P);assert len(a)==M*len(E)
    fact=[math.factorial(i)for i in range(K+1)];W=[math.prod(fact[x]for x in p)for p in P];n=diag=0
    for k,e in enumerate(E):
        num=[((e>>(2*i))&1)+((e>>(2*i+1))&1)for i in range(L)]
        doubl=sum(x==2 for x in num)
        for i,p in enumerate(P):
            v=W[i]*a[k*M+i]**2;n+=v;diag+=v*(5*doubl-16*sum(x*x for x in num)+25*sum(p))
    assert n>0
    # D(x)b†=(b†−x)D(x). Unnormalized M_p,q+1=p M_p−1,q−x M_p,q,
    # scaled by 5^(p+q): I(p,q+1)=25p I(p−1,q)−4s I(p,q).
    D={}
    for s in (-1,1):
        for p in range(K+1):D[p,0,s]=(4*s)**p
        for r in range(1,K+1):
            for p in range(K+1):D[p,r,s]=(25*p*D[p-1,r-1,s] if p else 0)-4*s*D[p,r-1,s]
    power=[5**i for i in range(2*K+1)]
    H=0;count=0
    for u in range(L-1):
        for i,j in ((u,u+1),(u+1,u)):
            # old p -> new q on acceptor i and donor j. All spectator excitations identical.
            T=[]
            for k,p in enumerate(P):
                spectator=math.prod(fact[p[z]]for z in range(L)if z not in (i,j))
                for x,y in product(range(K+1),repeat=2):
                    q=list(p);q[i]=x;q[j]=y;q=tuple(q)
                    if q not in I:continue
                    factor=D[x,p[i],1]*D[y,p[j],-1]*spectator*power[2*K-x-y-p[i]-p[j]]
                    if factor:T.append((k,I[q],factor))
            for ix,e in enumerate(E):
                for spin in (0,1):
                    dest=2*i+spin;src=2*j+spin
                    if (e>>dest)&1 or not(e>>src)&1:continue
                    # Direct sign of CAR action in site-major order, independent of spin-major sign shortcut.
                    before_src=(e&((1<<src)-1)).bit_count()
                    f=e^(1<<src);before_dest=(f&((1<<dest)-1)).bit_count();g=f^(1<<dest)
                    iy=Q[g];sg=signs[ix]*signs[iy]*(-1)**(before_src+before_dest)
                    off1=ix*M;off2=iy*M
                    H+=sg*sum(a[off1+p]*a[off2+q]*coef for p,q,coef in T)
                    count+=len(T)
    assert n==int(expected["norm"]) and diag==int(expected["diag5"]) and H==2*int(expected["hop_scaled"]) and power[-1]==int(expected["hop_den"]) and count==2*expected["hop_terms"]
    # Independent directed alternating Taylor e^-16/25; odd/even 79/80.
    x=F(16,25);v=F(1);t=F(1)
    for k in range(1,80):t*=-x/k;v+=t
    lo=v;hi=v-t*x/80;assert 0<lo<hi<1
    coefficient=F(-H,power[-1]*n);di=F(diag,5*n)
    lower=di+min(coefficient*lo,coefficient*hi);upper=di+max(coefficient*lo,coefficient*hi)
    assert F(expected["lower_total"])<=lower<=upper<=F(expected["upper_total"])
    assert F(math.ceil(upper/L*10**12),10**12)==F(expected["upper_per_site"])
    print("independent site-major all directed",L,K,"norm",n,"diag",diag,"hop x2",H,"terms",count,"upper/site",expected["upper_per_site"],flush=True)
    return upper
def verify_all(data,expected):
    # No JS numeric conversion of exact witness outputs; corrected results use literal decimal strings.
    assert all(isinstance(b[k],str)for b in expected["blocks"]for k in ("norm","diag5","hop_scaled","hop_den"))
    U={x["L"]:run_independent(x,b)for x,b in zip(data,expected["blocks"])}
    def up(x):return F(math.ceil(x*10**12),10**12)
    A=up((5*U[6]+U[2])/32);B=up(U[6]/6)
    assert A==F(expected["AP32_O32"]) and B==F(expected["AP504"])
    assert 5*6+2==32 and 84*6==504
    assert A*32==F("-194.663979443936") and B*504==F("-3067.586996979960")
    print("actual block transfers",A,B,"raw totals",A*32,B*504,flush=True)

if __name__=="__main__":
 from pathlib import Path
 hashes=["331ea597a4729aca336bb7d0f4e627f8021d8ace","c87482af14cb51024d22bd99a2ba37c5b7ac1d0f","be2441c93247a9b908baaf23b10f4ce44bce6371","c56e2f2c07c798ceff8774975b0b4185c7a952df","70429d67993eb43284a426516ef677d776c6484c"]
 parts=[Path(f"witness{i}.part").read_bytes()for i in range(1,6)]
 for b,h in zip(parts,hashes):assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==h
 data=json.loads(b"".join(parts));expected=json.loads(Path("result-exact.json").read_text())
 for name,sha in [("certify.py","166672c97b0c74eaed63ca23ce6a51fac25f54ce"),("alternate.py","c192c02c1fd66e5d9c6e8057333fe3f1c8198b4a")]:
  b=Path(name).read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==sha
  ns={"__name__":"audit"};exec(compile(b,name,"exec"),ns);rows=[ns["run"](x)for x in data]
  for a,b in zip(rows,expected["blocks"]):
   for k,v in a.items():assert str(v)==str(b[k])
  print(name,"entire corrected exact result match")
 verify_all(data,expected)
