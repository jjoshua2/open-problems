EXPECTED={"old":"8001 999999999999522546641605 291353832662583534436995242\n3 -138312687931834306404354307\n4 -99768854590938973054862828\n8 -133029263918089119234527671\n11 -149019635185108157527043402\n12 -55903528441996767659503585\n16 -29857139926322638198516216\n19 -45654111130803647523532027\n20 -46063124990769953983269967\n24 -47176716534777713415314085\n27 4498711596858761399552288\n32 -11998988095065373791357894\n35 2651920980579599169128890\n36 1342661452927888080867617\n40 278666932394431840957475\n43 282384433916376360137193\n44 236416408146092844548146\n48 -20505621330475785159105\n51 131028709539699505771512\n52 125991379168349650398167\n56 -44241878176139814054495\n59 -24760222101223177360057\n64 -626095490185724689576\n67 -2082857087959920420114\n68 -2632730078686912733398\n72 -1903426211107196294464\n75 -2109950305301835925806\n76 -673182261802357257675\n80 -413325127246455087538\n","truncated":"8001 998645011073061338953299 290944627937976794669222586\n3 -138161698762300658084673026\n4 -99658486746610078628382512\n8 -132870791242928437088985910\n11 -148361923457681267579695118\n12 -55830197172915784527867290\n16 -29816704599091201065274900\n19 -45584769497809864802030080\n20 -45998850717834625310202296\n24 -47118229213221128473552890\n27 4505215799037645539639934\n32 -11983022109911261094464070\n35 2658974144408455813888112\n36 1342434928497017800922524\n40 278637484382500562142224\n43 284616354840230366836580\n44 236416458503382836974992\n48 -20505580299073637690328\n51 132144649638032969743834\n52 125991383619296957252880\n56 -44241796171949169772800\n59 -24760222038099224764608\n64 -626095489839670030872\n67 -2082857087505934354176\n68 -2632730074205501380224\n72 -1903426208725364750328\n75 -2109950304965556612672\n76 -673182259522217803104\n80 -413325127264189525656\n","full":"8165 999122007923839719401136 291088680986911865564469360\n3 -138214728225258201968154544\n4 -99697997229825573950253840\n8 -132929754685314309168788064\n11 -148895021763029329862553648\n12 -55856094224341000557759096\n16 -29833081754942358746895960\n19 -45608130611301354130294416\n20 -46020973358859507552744912\n24 -47137397322462360408818784\n27 4504979688992740233582272\n32 -11988531884607780967895808\n35 2656940876777844142684128\n36 1343407843611950277619944\n40 278906135511018548800800\n43 283893412995558471908880\n44 236416458503382836974992\n48 -20505580299073637690328\n51 131783178715697022279984\n52 125991383619296957252880\n56 -44241796171949169772800\n59 -24760222038099224764608\n64 -626095489839670030872\n67 -2082857087505934354176\n68 -2632730074205501380224\n72 -1903426208725364750328\n75 -2109950304965556612672\n76 -673182259522217803104\n80 -413325127264189525656\n","complete":"8165 999122007923839719401136 291088680986911865564469360\n3 -138214728225258201968154544\n4 -99697997229825573950253840\n8 -132929754685314309168788064\n11 -148895021763029329862553648\n12 -55856094224341000557759096\n16 -29833081754942358746895960\n19 -45608130611301354130294416\n20 -46020973358859507552744912\n24 -47137397322462360408818784\n27 4504979688992740233582272\n32 -11988531884607780967895808\n35 2656940876777844142684128\n36 1343407843611950277619944\n40 278906135511018548800800\n43 283893412995558471908880\n44 236416458503382836974992\n48 -20505580299073637690328\n51 131783178715697022279984\n52 125991383619296957252880\n56 -44241796171949169772800\n59 -24760222038099224764608\n64 -626095489839670030872\n67 -2082857087505934354176\n68 -2632730074205501380224\n72 -1903426208725364750328\n75 -2109950304965556612672\n76 -673182259522217803104\n80 -413325127264189525656\n"}
import base64,gzip,json,hashlib,itertools,collections,math,time,sys
from fractions import Fraction as F
from bisect import bisect_left
from collections import Counter,deque
def read(s,sha):
    b=base64.b64decode(s);assert hashlib.sha256(b).hexdigest()==sha
    return gzip.decompress(b)
if len(sys.argv)==3:
    import pathlib
    dat=[base64.b64encode(pathlib.Path(sys.argv[i]).read_bytes()).decode() for i in (1,2)]
else:
    dat=[BASIS,COEFF]
old=[tuple(map(int,l.split())) for l in read(dat[0],"53e3932d27295f3efe4e71fc91d8dcb44af28b91b0326550d414354710f45fc0").decode().splitlines()]
coeff=json.loads(read(dat[1],"8883d3007361bb23153df6235e4b0a2d96bcf3c484c4fd401d50e4839224501b"))["coeffs"]
# independently enumerate primitive reciprocal indices, then map to physical Cartesian
A=((0,F(1,2),F(1,2)),(F(1,2),0,F(1,2)),(F(1,2),F(1,2),0))
B=((-1,1,1),(1,-1,1),(1,1,-1))
assert [[sum(A[i][l]*B[j][l] for l in range(3)) for j in range(3)] for i in range(3)]==[[int(i==j) for j in range(3)] for i in range(3)]
def q2(q):return sum(x*x for x in q)
def trans(m):return tuple(sum(m[i]*B[i][j] for i in range(3)) for j in range(3))
k=sorted({trans(m) for m in itertools.product(range(-5,6),repeat=3) if q2(trans(m))<=24},key=lambda p:(q2(p),p))
K=len(k);assert K==137
assert all((p[0]-p[1])%2==(p[0]-p[2])%2==0 for p in k)
ki={q:i for i,q in enumerate(k)}
ref=tuple(range(27))+tuple(range(K,K+27))
assert old[0]==ref and len(old)==len(coeff)==8001 and len(set(old))==8001
assert all(type(c)==int and abs(c)<=10**12 for c in coeff)
def valid(d):return len(d)==54 and tuple(sorted(set(d)))==d and all(0<=x<2*K for x in d) and sum(x<K for x in d)==27 and all(sum(k[x%K][j] for x in d)==0 for j in range(3))
assert all(map(valid,old))
# signed action generated by swaps, coordinate reflections, species exchange, BFS
def pgen(f,swap=0):return tuple(ki[f(k[i%K])]+K*((i//K)^swap) for i in range(2*K))
gens=[pgen(lambda p:(p[1],p[0],p[2])),pgen(lambda p:(p[0],p[2],p[1]))]+[pgen(lambda p,j=j:tuple(-v if i==j else v for i,v in enumerate(p))) for j in range(3)]+[pgen(lambda p:p,1)]
def act(d,p):
    a=[p[x] for x in d];s=tuple(sorted(a));ix={x:i for i,x in enumerate(s)}
    perm=[ix[x] for x in a];seen=set();c=0
    for i in range(len(d)):
        if i in seen:continue
        c+=1
        while i not in seen:seen.add(i);i=perm[i]
    return s,(-1)**(len(d)-c)
start=tuple(range(2*K));G={start:1};queue=deque([start])
while queue:
    p=queue.popleft()
    for g in gens:
        gp=tuple(g[x] for x in p);r,z=act(ref,g);assert r==ref;sg=G[p]*z
        if gp in G:assert G[gp]==sg
        else:G[gp]=sg;queue.append(gp)
assert len(G)==96
D=dict(zip(old,coeff));C={};orbits=[];seen=set()
for d in old:
    if d in seen:continue
    O={}
    for p,ch in G.items():
        e,z=act(d,p);s=ch*z
        if e in O:assert O[e]==s
        O[e]=s
    assert not set(O)&seen;seen.update(O)
    num=sum(D.get(e,0)*s for e,s in O.items());a=round(F(num,len(O)))
    for e,s in O.items():C[e]=a*s
    orbits.append((d,O))
assert all(map(valid,C))
def guard(C):
    if set(C)!=seen:return False
    return all(C[e]==C[d]*s for d,O in orbits for e,s in O.items())
assert guard(C) and not guard(D)
dd,O=next((d,O) for d,O in orbits if len(O)>1)
f=next(e for e in O if e!=dd);bad=C.copy();bad[f]+=1;assert not guard(bad);del bad[f];assert not guard(bad)
print("closure",len(orbits),len(C),len(set(C)-set(D)),Counter(len(O) for d,O in orbits),"mismatch",sum(C[d]!=D[d] for d in D),flush=True)
# independent signed CAR by sorted list removal and insertion, not bit-prefix count
Q=[[q2(tuple(x-y for x,y in zip(k[i%K],k[j%K]))) for j in range(2*K)] for i in range(2*K)]
masks=lambda d:sum(1<<x for x in d)
def occ(m):
    o=[]
    while m:
        b=m&-m;o.append(b.bit_length()-1);m-=b
    return o
def hop(d,e,removed,added):
    i,j=removed;a,b=added
    di=(i<K)==(a<K) and (j<K)==(b<K)
    ex=(i<K)==(b<K) and (j<K)==(a<K)
    if not(di or ex):return None
    if any(k[i%K][l]+k[j%K][l]!=k[a%K][l]+k[b%K][l] for l in range(3)):return None
    p=Q[i][a] if di else 0;q=Q[j][a] if ex else 0
    if p==q:return None
    o=list(d);s=1
    for x in (i,j):
        ix=bisect_left(o,x);assert o[ix]==x;s*=(-1)**ix;o.pop(ix)
    for x in (b,a):
        ix=bisect_left(o,x);assert ix==len(o) or o[ix]!=x;s*=(-1)**ix;o.insert(ix,x)
    assert tuple(o)==e
    return p,q,s
def row(C,rs):
    start=time.monotonic();lst=[(masks(d),d,z) for d,z in C.items()];V=Counter();Z=T=ct=nn=0
    for d,m in rs:
        z=C[d];w=m*z*z;Z+=w;T+=w*sum(q2(k[x%K])for x in d)
        for i,j in itertools.combinations(d,2):
            if (i<K)==(j<K):V[Q[i][j]]-=w
        dm=masks(d)
        for em,e,ce in lst:
            ct+=1
            if (dm^em).bit_count()!=4:continue
            out=hop(d,e,occ(dm&~em),occ(em&~dm))
            if out is None:continue
            p,q,s=out;w=m*z*ce*s;nn+=m
            if p:V[p]+=w
            if q:V[q]-=w
    assert Z==sum(c*c for c in C.values())
    assert T==sum(c*c*sum(q2(k[x%K])for x in d)for d,c in C.items())
    print("counts",ct,nn,"time",time.monotonic()-start,flush=True)
    return "\n".join([f"{len(C)} {Z} {T}"]+[f"{i} {v}" for i,v in sorted(V.items()) if v])+"\n"
for name,S,rs in [('complete',C,[(d,len(O)) for d,O in orbits]),('old',D,[(d,1)for d in D]),('truncated',{d:C[d]for d in D},[(d,1)for d in D]),('full',C,[(d,1)for d in C])]:
    print("STREAM",name,flush=True);out=row(S,rs);assert out==EXPECTED[name];print(out,flush=True)
