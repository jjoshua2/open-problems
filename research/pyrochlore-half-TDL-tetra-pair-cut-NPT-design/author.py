#!/usr/bin/env python3
"""Source-only exact author lane. No numpy, no floating operator arithmetic."""
import argparse,hashlib,itertools,json,os,re,resource,sys,time
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

AS=128*2**20;DISK=16*2**20;CAP=180
def req(x,m):
    if not x:raise ValueError(m)
def sha(x):return hashlib.sha256(x).hexdigest()
def filehash(p):return sha(Path(p).read_bytes())
def blob(p):
    x=Path(p).read_bytes();return hashlib.sha1(b"blob "+str(len(x)).encode()+b"\0"+x).hexdigest()
def canon(x):return json.dumps(x,sort_keys=True,separators=(",",":"),ensure_ascii=True).encode()
def digest(x):return sha(canon(x))
def pairs(xs):
    d={}
    for k,v in xs:req(k not in d,"duplicate JSON key");d[k]=v
    return d
def readj(p):
    def no(s):raise ValueError("nonfinite JSON")
    return json.loads(Path(p).read_text(),object_pairs_hook=pairs,parse_constant=no)
def hexn(x,n):return type(x) is str and re.fullmatch("[0-9a-f]{"+str(n)+"}",x) is not None
def fraction(s):
    req(type(s) is str and len(s)<100 and re.fullmatch(r"-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?",s),"literal rational")
    a=F(s);req(str(a)==s,"canonical rational");return a
def envint(k):
    x=os.environ[k];req(re.fullmatch(r"[0-9]+",x) is not None,k);return int(x)
def guard(extra=0):
    cpu,start,hard=map(envint,("CPU","START_EPOCH","HARD_EPOCH"))
    req(envint("CAP_SECONDS")==CAP and hard==start+CAP and start<=time.time()<hard,"original absolute clock")
    req(os.sched_getaffinity(0)=={cpu},"one assigned CPU")
    a,b=resource.getrlimit(resource.RLIMIT_AS);req(0<a<=AS and 0<b<=AS,"hard AS")
    req(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024<=AS,"RSS")
    n=extra
    for p in Path(".").rglob("*"):
        req(not p.is_symlink(),"scratch symlink")
        if p.is_file():n+=p.stat().st_size
    req(n<=DISK,"aggregate scratch")
    return cpu,start,hard
def emit(x):
    b=canon(x)+b"\n";guard(len(b));sys.stdout.buffer.write(b);sys.stdout.buffer.flush();guard()
REJECTION_BUFFER=[]
def fail(fn,expected):
    if type(expected) is str:expected=(expected,)
    try:fn()
    except ValueError as e:
        msg=str(e);req(msg in expected,"wrong rejection reason: "+msg)
        REJECTION_BUFFER.append(msg);return True
    raise ValueError("mutant accepted")
# Real integer matrices; index bits from a,b,c,d are positions 3,2,1,0.
def eye(n):return tuple(tuple(int(i==j) for j in range(n)) for i in range(n))
I=eye(16)
def mulc(a,c):return tuple(tuple(c*x for x in r) for r in a)
O=mulc(I,0)
def add(*m):return tuple(tuple(sum(x[i][j] for x in m) for j in range(len(m[0]))) for i in range(len(m[0])))
def sub(a,b):return add(a,mulc(b,-1))
def trans(a):return tuple(zip(*a))
def mm(a,b):return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in zip(*b)) for r in a)
def tr(a):return sum(a[i][i] for i in range(len(a)))
def kron(a,b):return tuple(tuple(x*y for x in r for y in s) for r in a for s in b)
X=((0,1),(1,0));Y=((0,1),(-1,0));Z=((1,0),(0,-1));I2=eye(2)
def embed(ops):
    z=((1,),)
    for i in range(4):z=kron(z,ops.get(i,I2))
    return z
def swap(i,j):
    req(type(i) is int and type(j) is int and 0<=i<j<4,"swap index")
    a,b=1<<(3-i),1<<(3-j)
    def to(k):return k^(a|b) if bool(k&a)!=bool(k&b) else k
    return tuple(tuple(int(r==to(c)) for c in range(16)) for r in range(16))
def dot4(i,j):return sub(mulc(swap(i,j),2),I)
def pauli4(i,j,wrong=False):
    return add(embed({i:X,j:X}),mulc(embed({i:Y,j:Y}),1 if wrong else -1),embed({i:Z,j:Z}))
def pt(a,mask):
    req(type(mask) is int and 0<mask<16,"PT mask")
    return tuple(tuple(a[(i&~mask)|(j&mask)][(j&~mask)|(i&mask)] for j in range(16)) for i in range(16))
def reversal(a,mask=3):
    v=embed({i:Y for i in range(4) if mask&(1<<(3-i))})
    return mm(mm(v,pt(a,mask)),trans(v))
def psd(a):
    req(a==trans(a),"symmetric PSD input")
    z=[list(map(F,r)) for r in a];rank=0
    for k in range(len(z)):
        p=z[k][k];req(p>=0,"negative pivot")
        if not p:
            req(all(z[k][j]==0 for j in range(k+1,len(z))),"zero pivot with nonzero row")
            continue
        rank+=1
        for i in range(k+1,len(z)):
            for j in range(i,len(z)):
                z[i][j]-=z[k][i]*z[k][j]/p;z[j][i]=z[i][j]
    return rank
def proj(a,k,rank):
    req(a==trans(a) and mm(a,a)==mulc(a,k) and tr(a)==rank*k,"projector identity/rank")
def dot(i,j):return dot4(*sorted((i,j)))
def cut(A):
    A=tuple(A);B=tuple(i for i in range(4) if i not in A)
    req(len(A)==len(B)==2 and len(set(A))==2,"two plus two cut")
    a=add(mulc(I,3),dot(*A));b=add(mulc(I,3),dot(*B))
    d=add(*(dot(i,j) for i in A for j in B));p=mm(a,b);d2=mm(d,d)
    q=mm(p,sub(sub(mulc(I,32),mulc(d,4)),d2)) # 512 Q
    w=mm(p,sub(mulc(I,32),d2))                # 512 W_new
    r=mm(p,sub(d2,mulc(I,16)))               # 768 P_110
    old=add(a,d)                             # 4 W_old
    mask=sum(1<<(3-j) for j in B)
    return {"A":A,"B":B,"mask":mask,"a4":a,"b4":b,"d4":d,"q512":q,"w512":w,"r768":r,"old4":old,"ptw512":pt(w,mask),"ptold4":pt(old,mask)}
def verify_cut(z):
    A,B=tuple(z["A"]),tuple(z["B"]);req(len(A)==len(B)==2 and sorted(A+B)==list(range(4)),"cut labels")
    req(set(z)=={"A","B","mask","a4","b4","d4","q512","w512","r768","old4","ptw512","ptold4"},"cut schema")
    mask=sum(1<<(3-j) for j in B);req(z["mask"]==mask,"both B bits")
    a,b,d,q,w,r,o,t,to=(z[k] for k in ("a4","b4","d4","q512","w512","r768","old4","ptw512","ptold4"))
    req(all(len(x)==16 and all(len(row)==16 and all(type(c) is int for c in row) for row in x) for x in (a,b,d,q,w,r,o,t,to)),"integer matrix shapes")
    req(a==add(mulc(I,3),dot(*A)) and b==add(mulc(I,3),dot(*B)),"pair Casimir")
    req(d==add(*(dot(i,j) for i in A for j in B)),"four physical cross edges")
    proj(a,4,12);proj(b,4,12)
    p=mm(a,b);proj(p,16,9)
    req(mm(a,b)==mm(b,a) and mm(d,p)==mm(p,d) and mm(d,p)==mulc(d,16),"triplet support")
    d2=mm(d,d)
    req(reversal(a,mask)==a and reversal(b,mask)==b and reversal(p,mask)==p,"triplet factors under PT")
    req(reversal(d,mask)==mulc(d,-1) and reversal(d2,mask)==add(d2,mulc(d,4)),"D and D squared PT identity")
    req(q==mm(p,sub(sub(mulc(I,32),mulc(d,4)),d2)) and w==mm(p,sub(mulc(I,32),d2)),"Q/W formulas")
    req(r==mm(p,sub(d2,mulc(I,16))) and o==add(a,d),"secondary/old formulas")
    proj(q,512,3);proj(r,768,1)
    req(mm(d,q)==mulc(q,-4) and mm(d,r)==mulc(r,-8),"S=1 / S=0 selection")
    req(reversal(q,mask)==w and pt(w,mask)==t,"W is reversed Q")
    req(t==trans(t) and mm(t,t)==mulc(t,512) and tr(t)==1536,"norm-one partial transpose")
    req(psd(t)==3 and psd(sub(mulc(I,512),t))==13,"sharp 0<=PT<=I")
    req(to==pt(o,mask) and reversal(o,mask)==sub(a,d),"old witness PT identity")
    req(psd(to)==7 and psd(sub(mulc(I,12),to))==15,"old norm-three")
    return True
def cut_normalization(count,divisor):
    req(type(count) is int and count==6,"all six cuts")
    req(type(divisor) is int and divisor==count,"six-cut divisor")
    return F(1,divisor)
def verify_twirl(rows,divisor=6):
    inv=cut_normalization(len(rows),divisor)
    req({tuple(x["A"]) for x in rows}==set(itertools.combinations(range(4),2)),"all six cuts")
    for z in rows:verify_cut(z)
    h=add(*(dot(i,j) for i,j in itertools.combinations(range(4),2)))
    p0=mm(add(h,mulc(I,2)),sub(h,mulc(I,6)))     # 48 P0
    p2=mm(add(h,mulc(I,6)),add(h,mulc(I,2)))     # 96 P2
    p1=sub(sub(mulc(I,96),mulc(p0,2)),p2)        # 96 P1
    proj(p0,48,2);proj(p1,96,9);proj(p2,96,5)
    req(mm(p0,p1)==mm(p0,p2)==mm(p1,p2)==O,"total spin orthogonality")
    req(mm(h,p0)==mulc(p0,-6) and mm(h,p1)==mulc(p1,-2) and mm(h,p2)==mulc(p2,6),"total spin Casimir")
    sw=add(*(z["w512"] for z in rows));so=add(*(z["old4"] for z in rows));sr=add(*(z["r768"] for z in rows))
    req(mulc(sw,inv/F(512))==sub(add(mulc(I,F(1,2)),mulc(h,F(1,6))),mulc(p2,F(1,96))),"six-cut new identity")
    req(mulc(so,inv/F(4))==add(mulc(I,F(3,4)),mulc(h,F(5,24))),"six-cut old identity")
    req(mulc(sr,inv/F(768))==mulc(p0,F(1,96)),"six-cut rank-one interpretation")
    return {"H4":h,"P0_48":p0,"P1_96":p1,"P2_96":p2,"sumW512":sw,"sumOld4":so,"sumP110_768":sr}
def all_matrices():
    rows=[cut(A) for A in itertools.combinations(range(4),2)];tw=verify_twirl(rows)
    return rows,tw
def vector(d):return tuple(d.get(i,0) for i in range(16))
def exp(a,v):return F(sum(v[i]*a[i][j]*v[j] for i in range(16) for j in range(16)),sum(t*t for t in v))
def edge(a,b):
    req(a!=b,"self edge");return tuple(sorted((a,b)))
def incidence(sites,tets,site_freq,bond_degree):
    req(len(set(sites))==len(sites),"duplicate sites")
    S=set(sites);sc=Counter();edges=Counter();cut_rows=[];cross=Counter();aa=Counter();bb=Counter()
    req(len(set(tets))==len(tets),"duplicate tetra")
    for t in tets:
        req(len(t)==4 and len(set(t))==4 and set(t)<=S and tuple(sorted(t))==tuple(t),"tetra four distinct labeled vertices")
        sc.update(t)
        for i,j in itertools.combinations(t,2):edges[edge(i,j)]+=1
        for A in itertools.combinations(t,2):
            B=tuple(v for v in t if v not in A);cut_rows.append((t,A,B));aa[edge(*A)]+=1;bb[edge(*B)]+=1
            for i in A:
                for j in B:cross[edge(i,j)]+=1
    # Check physical bond uniqueness before the site-frequency predicate.
    req(all(v==1 for v in edges.values()),"physical bond shared by tets")
    req(sc==Counter({s:site_freq for s in S}),"site incidence")
    deg=Counter(v for k in edges for v in k);req(deg==Counter({s:bond_degree for s in S}),"physical degree")
    req(aa==edges and bb==edges and cross==Counter({k:4 for k in edges}),"six cut internal/peripheral incidences")
    return edges,cut_rows,sc,aa,bb,cross
def compare_supplied_edges(derived,supplied):
    req(type(supplied) is set and set(derived)==supplied,"independent supplied physical edges")
    return True
def scope_guard(scope,official,illustrative_L):
    keys={"model","lattice","instance_id","boundary","n_sites","spin","J","raw_factor","energy_units","state_scope","temperature","geometry_only_L","finite_energy_claim"}
    req(type(scope) is dict and set(scope)==keys,"scope schema")
    req(type(official) is dict and all(type(official.get(k)) is str and scope[k]==official[k] for k in ("model","lattice","instance_id","boundary","n_sites")) and official.get("params")=={},"official metadata match")
    req(scope["temperature"]=="0" and scope["state_scope"]=="ground-energy-density-approaching","ground energy scope")
    req(scope["boundary"]=="TDL" and scope["n_sites"]=="inf" and scope["finite_energy_claim"] is False,"TDL only, no finite energy claim")
    req(scope["spin"]=="1/2" and scope["J"]=="1" and type(scope["raw_factor"]) is int and scope["raw_factor"]==4 and scope["energy_units"]=="physical-SdotS-per-site","scope physical units")
    req(type(scope["geometry_only_L"]) is int and scope["geometry_only_L"]==illustrative_L and type(illustrative_L) is int and illustrative_L>=3,"illustrative geometry only")
    return True
def units(scale,spin_per_tetra,centers_per_spin):
    req(type(scale) is F and scale==F(1,2) and type(spin_per_tetra) is int and spin_per_tetra==4 and type(centers_per_spin) is int and centers_per_spin==2,"spin/volume units")
def scalar(u,p2=F(0),cut_count=6,divisor=6):
    cut_normalization(cut_count,divisor)
    req(p2>=0 and p2<=1,"p2 probability")
    return {"new":max(F(0),-F(1,2)-F(4,3)*u+p2),"old":max(F(0),(-F(3,4)-F(5,3)*u)/3),"p110":max(F(0),-F(1,4)-u)}
def generic():
    req("PYRO_TETRA_TARGET_TOKEN" not in os.environ,"target token present")
    out={};rejections={};req(not REJECTION_BUFFER,"clean rejection buffer")
    def check(name,c):
        req(c,name);out[name]=True
        if REJECTION_BUFFER:
            rejections[name]=list(REJECTION_BUFFER);REJECTION_BUFFER.clear()
    rows,tw=all_matrices();z=rows[0];m=z["mask"]
    check("Pauli-swap",all(pauli4(i,j)==dot4(i,j) for i,j in itertools.combinations(range(4),2)))
    check("wrong-Y-sign",fail(lambda:req(pauli4(0,2,True)==dot4(0,2),"Y mutation"),"Y mutation"))
    def mut(k,a,reason):
        n=dict(z);n[k]=a;return fail(lambda:verify_cut(n),reason)
    check("wrong-pair-scale",mut("a4",mulc(z["a4"],2),"pair Casimir"))
    check("omitted-pair-projector",mut("q512",sub(sub(mulc(I,32),mulc(z["d4"],4)),mm(z["d4"],z["d4"])),"Q/W formulas"))
    check("wrong-Q-rank",mut("q512",O,"Q/W formulas"))
    check("wrong-S0-for-S1",mut("q512",mulc(z["r768"],2),"Q/W formulas"))
    check("single-B-bit",mut("ptw512",pt(z["w512"],1),"W is reversed Q"))
    check("bad-PT-D2-sign",mut("w512",mm(mm(z["a4"],z["b4"]),add(sub(mulc(I,32),mm(z["d4"],z["d4"])),mulc(z["d4"],8))),"Q/W formulas"))
    check("wrong-PT-norm",fail(lambda:psd(sub(mulc(I,256),z["ptw512"])),("negative pivot","zero pivot with nonzero row")))
    check("old-wrong-PT-norm",fail(lambda:psd(sub(mulc(I,8),z["ptold4"])),("negative pivot","zero pivot with nonzero row")))
    check("wrong-resonance",mut("r768",O,"secondary/old formulas"))
    check("omitted-cut",fail(lambda:verify_twirl(rows[:-1]),"all six cuts"))
    check("duplicate-cut",fail(lambda:verify_twirl(rows[:-1]+[rows[0]]),"all six cuts"))
    check("wrong-complement",mut("B",(0,3),"cut labels"))
    check("wrong-cut-divisor",fail(lambda:verify_twirl(rows,3),"six-cut divisor") and fail(lambda:scalar(F(-3,5),cut_count=6,divisor=3),"six-cut divisor"))
    v=vector({3:2,12:2,5:-1,6:-1,9:-1,10:-1})
    check("triplet-pair-singlet",exp(z["q512"],v)==0 and exp(z["w512"],v)==-512 and exp(z["r768"],v)==768 and exp(z["old4"],v)==-4)
    v=vector({3:1});check("opposed-product",exp(z["w512"],v)>=0)
    v=vector({5:1,6:-1,9:-1,10:1})
    check("pair-singlet-product",all(exp(z[k],v)==0 for k in ("q512","w512","r768","old4")))
    # Rank-two B-transposed Bell witness on unrelated product-space labels.
    v=vector({0:1,10:1});bell=tuple(tuple(x*y for y in v) for x in v);ptb=pt(bell,3)
    check("Bell-PT-control",tr(ptb)==2 and tr(mm(ptb,ptb))==4 and psd(add(ptb,I))==15 and fail(lambda:psd(ptb),("negative pivot","zero pivot with nonzero row")))
    sites=list(range(10,18));tets=[(10,11,12,13),(14,15,16,17)]
    e,rr,sc,a,b,c=incidence(sites,tets,1,3)
    check("invented-K4-cover",len(e)==12 and len(rr)==12 and sum(c.values())==48)
    supplied={(10,11),(10,12),(10,13),(11,12),(11,13),(12,13),(14,15),(14,16),(14,17),(15,16),(15,17),(16,17)}
    check("supplied-edges-positive",compare_supplied_edges(e,supplied))
    check("supplied-edge-removal",fail(lambda:compare_supplied_edges(e,supplied-{(10,11)}),"independent supplied physical edges"))
    check("supplied-edge-addition",fail(lambda:compare_supplied_edges(e,supplied|{(10,17)}),"independent supplied physical edges"))
    check("duplicate-tetra",fail(lambda:incidence(sites,tets+[tets[0]],1,3),"duplicate tetra"))
    check("omitted-tetra",fail(lambda:incidence(sites,tets[:1],1,3),"site incidence"))
    check("shared-pair",fail(lambda:incidence(list(range(10,16)),[(10,11,12,13),(10,11,14,15),(12,13,14,15)],2,5),"physical bond shared by tets"))
    check("wrong-site-multiplicity",fail(lambda:incidence(sites,tets,2,3),"site incidence"))
    check("wrong-degree",fail(lambda:incidence(sites,tets,1,6),"physical degree"))
    units(F(1,2),4,2)
    check("Pauli-normalization",fail(lambda:units(F(1),4,2),"spin/volume units"))
    check("tetra-factor",fail(lambda:units(F(1,2),4,1),"spin/volume units"))
    official={"model":"ToySpin","lattice":"invented","instance_id":"ToySpin/invented_inf","boundary":"TDL","n_sites":"inf","params":{}}
    scope={k:v for k,v in official.items() if k!="params"}
    scope.update(spin="1/2",J="1",raw_factor=4,energy_units="physical-SdotS-per-site",state_scope="ground-energy-density-approaching",temperature="0",geometry_only_L=5,finite_energy_claim=False)
    check("toy-scope-positive",scope_guard(scope,official,5))
    check("thermal-scope-mutant",fail(lambda:scope_guard(dict(scope,temperature="1/20"),official,5),"ground energy scope"))
    check("small-finite-scope-mutant",fail(lambda:scope_guard(dict(scope,boundary="P",n_sites="20",finite_energy_claim=True),dict(official,boundary="P",n_sites="20"),5),"TDL only, no finite energy claim"))
    check("finite-claim-mutant",fail(lambda:scope_guard(dict(scope,finite_energy_claim=True),official,5),"TDL only, no finite energy claim"))
    check("official-metadata-mutant",fail(lambda:scope_guard(dict(scope,lattice="other"),official,5),"official metadata match"))
    a=scalar(F(-3,5),F(1,10));b=scalar(F(-3,5))
    check("toy-scalar",a=={"new":F(2,5),"old":F(1,12),"p110":F(7,20)} and b["new"]==F(3,10))
    check("p2-sign",a["new"]>b["new"] and fail(lambda:scalar(F(-3,5),F(-1,10)),"p2 probability"))
    check("noncanonical-rational",all(fail(lambda x=x:fraction(x),reason) for x,reason in (("2/4","canonical rational"),("-0","canonical rational"),("01","literal rational"),(True,"literal rational"),(0.5,"literal rational"))))
    req(not REJECTION_BUFFER,"unrecorded negative")
    return {"mode":"generic","status":"PASS","checks":out,"rejections":rejections,"matrix_sha256":digest([rows,tw])}
# Target constants and physical geometry are confined to target source/geometry calls.
def source(path):
    s=readj(path)
    expected={"schema","claim_commit","source_ref","source_blobs","U","p0_lower","L","offsets","deltas","primitive","scope"}
    req(type(s) is dict and set(s)==expected and s["schema"]=="pyrochlore-half-tetra-pair-NPT-v1" and hexn(s["claim_commit"],40) and hexn(s["source_ref"],40),"literal source schema")
    pins={"upper_readme":("UPPER-README.md","1165e280ca2aeabfdd49aedc8721977ea51c588c"),"triplet_readme":("TRIPLET-README.md","384a14148ea64de2d4f2810b0a8b5c4aa58c7a29"),"triplet_audit":("TRIPLET-AUDIT.md","2424aff0f8525118c07cb9c170d9ca49110f5a55"),"triplet_rows":("TRIPLET-ROWS.json","dd3de59e00b4a260275aef8650d9cd3b066ef579"),"official":("official.json","94098c095d1818765e1a2544a536fcebc9a6684d")}
    req(s["source_blobs"]=={k:h for k,(_,h) in pins.items()} and all(blob(f)==h for f,h in pins.values()),"exact source blobs")
    req(s["U"]=="-4886423/10000000" and s["p0_lower"]=="2386423/5000000" and type(s["L"]) is int and s["L"]==3,"fixed source")
    expected={"offsets":[[0,0,0],[-1,0,0],[0,-1,0],[0,0,-1]],"deltas":[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],"primitive":[[0,2,2],[2,0,2],[2,2,0]]}
    for k,v in expected.items():req(s[k]==v and all(type(a) is int for r in s[k] for a in r),k)
    official=readj("official.json")
    req(official.get("model")=="Heisenberg" and official.get("lattice")=="pyrochlore" and official.get("instance_id")=="Heisenberg/pyrochlore_inf","actual official model")
    scope_guard(s["scope"],official,s["L"])
    return s
def geom(s):
    L=s["L"];d=tuple(map(tuple,s["offsets"]));delta=tuple(map(tuple,s["deltas"]));prim=tuple(map(tuple,s["primitive"]))
    cells=list(itertools.product(range(L),repeat=3));sites=[(*r,i) for r in cells for i in range(4)]
    def mod(r,q):return tuple((x+y)%L for x,y in zip(r,q))
    A={r:[] for r in cells};B={r:[] for r in cells}
    for *rs,i in sites:
        r=tuple(rs);v=(*r,i);A[r].append(v);B[mod(r,d[i])].append(v)
    tets=sorted(tuple(sorted(t)) for t in list(A.values())+list(B.values()))
    edges,rows,sc,aa,bb,cross=incidence(sites,tets,2,6)
    N=len(sites);req(N==108 and len(tets)==54 and len(edges)==324 and len(rows)==324 and sum(cross.values())==1296,"literal quotient counts")
    # Independent literal metric-offset cross-check, not energy computation.
    offsets=[];ntest=0
    for q in itertools.product(range(-2,3),repeat=3):
        for i,j in itertools.product(range(4),repeat=2):
            x=tuple(2*sum(q[k]*prim[k][h] for k in range(3))+delta[j][h]-delta[i][h] for h in range(3))
            near=sum(t*t for t in x)==8
            shared=(i!=j and (q==(0,0,0) or tuple(q[k]+d[j][k] for k in range(3))==d[i]))
            req(near==shared,"metric/endpoint equivalence");ntest+=1
            if near:offsets.append((q,i,j))
    req(ntest==2000 and len(offsets)==24,"literal metric tests")
    metric={edge((*r,i),(*mod(r,q),j)) for r in cells for q,i,j in offsets}
    compare_supplied_edges(edges,metric)
    # Finite support cannot alias at all L>=3: different d offsets vary coordinate at most one.
    span=[max(x[k] for x in d)-min(x[k] for x in d) for k in range(3)];req(max(span)<3,"uniform distinct endpoints")
    return {"L":L,"N":N,"tetra":len(tets),"bonds":len(edges),"oriented_cuts":len(rows),"cross_count":sum(cross.values()),"A_count":sum(aa.values()),"B_count":sum(bb.values()),"metric_tests":ntest,"directed_offsets":len(offsets),"uniform_offset_spans":span,"tetra_rows":tets,"edge_rows":sorted(edges),"cut_rows":rows,"tetra_sha256":digest(tets),"edges_sha256":digest(sorted(edges)),"cuts_sha256":digest(rows)}
def manifest(path):
    z={}
    for line in Path(path).read_text().splitlines():
        m=re.fullmatch(r"([0-9a-f]{64})  ([A-Za-z0-9_.-]+)",line);req(m,"manifest syntax")
        h,n=m.groups();req(n not in z and Path(n).is_file() and not Path(n).is_symlink() and filehash(n)==h,"manifest member")
        z[n]=h
    req(set(("checker.py","GENERIC.json","SOURCE.json","UPPER-README.md","TRIPLET-README.md","TRIPLET-AUDIT.md","TRIPLET-ROWS.json","official.json","DESIGN.md","REVIEW.md","CLAIM.md"))<=set(z),"complete prelock")
    return z
def target(args):
    cpu,start,hard=guard();req(args.input=="SOURCE.json" and args.auth=="AUTH.json","fixed target files")
    req(hexn(args.input_sha256,64) and hexn(args.auth_sha256,64) and filehash(args.input)==args.input_sha256 and filehash(args.auth)==args.auth_sha256,"explicit file pins")
    req(os.environ.get("PYRO_TETRA_TARGET_TOKEN")==args.auth_sha256,"target token")
    raw=readj(args.input);req(type(raw) is dict and hexn(raw.get("claim_commit"),40),"claim pin")
    z=manifest("PRELOCK.sha256");req(Path(__file__).resolve()==Path("checker.py").resolve() and filehash(__file__)==z["checker.py"],"executed checker")
    a=readj(args.auth);expected={"status":"PASS","lane":"A","claim_commit":raw["claim_commit"],"input_sha256":args.input_sha256,"prelock_sha256":filehash("PRELOCK.sha256"),"checker_sha256":z["checker.py"],"generic_sha256":z["GENERIC.json"],"cpu":cpu,"start_epoch":start,"hard_epoch":hard,"cap_seconds":CAP,"as_bytes":AS,"rss_bytes":AS,"scratch_bytes":DISK}
    req(type(a) is dict and set(a)==set(expected) and all(type(a[k]) is type(v) and a[k]==v for k,v in expected.items()),"closed source-bound authorization")
    g=readj("GENERIC.json")
    names={"Pauli-swap","wrong-Y-sign","wrong-pair-scale","omitted-pair-projector","wrong-Q-rank","wrong-S0-for-S1","single-B-bit","bad-PT-D2-sign","wrong-PT-norm","old-wrong-PT-norm","wrong-resonance","omitted-cut","duplicate-cut","wrong-complement","wrong-cut-divisor","triplet-pair-singlet","opposed-product","pair-singlet-product","Bell-PT-control","invented-K4-cover","supplied-edges-positive","supplied-edge-removal","supplied-edge-addition","duplicate-tetra","omitted-tetra","shared-pair","wrong-site-multiplicity","wrong-degree","Pauli-normalization","tetra-factor","toy-scope-positive","thermal-scope-mutant","small-finite-scope-mutant","finite-claim-mutant","official-metadata-mutant","toy-scalar","p2-sign","noncanonical-rational"}
    req(set(g)=={"mode","status","checks","rejections","matrix_sha256"} and g["mode"]=="generic" and g["status"]=="PASS" and set(g["checks"])==names and all(v is True for v in g["checks"].values()) and hexn(g["matrix_sha256"],64),"all generic checks")
    reasons={"wrong-Y-sign":("Y mutation",),"wrong-pair-scale":("pair Casimir",),"omitted-pair-projector":("Q/W formulas",),"wrong-Q-rank":("Q/W formulas",),"wrong-S0-for-S1":("Q/W formulas",),"single-B-bit":("W is reversed Q",),"bad-PT-D2-sign":("Q/W formulas",),"wrong-PT-norm":(("negative pivot","zero pivot with nonzero row"),),"old-wrong-PT-norm":(("negative pivot","zero pivot with nonzero row"),),"wrong-resonance":("secondary/old formulas",),"omitted-cut":("all six cuts",),"duplicate-cut":("all six cuts",),"wrong-complement":("cut labels",),"wrong-cut-divisor":("six-cut divisor","six-cut divisor"),"Bell-PT-control":(("negative pivot","zero pivot with nonzero row"),),"supplied-edge-removal":("independent supplied physical edges",),"supplied-edge-addition":("independent supplied physical edges",),"duplicate-tetra":("duplicate tetra",),"omitted-tetra":("site incidence",),"shared-pair":("physical bond shared by tets",),"wrong-site-multiplicity":("site incidence",),"wrong-degree":("physical degree",),"Pauli-normalization":("spin/volume units",),"tetra-factor":("spin/volume units",),"thermal-scope-mutant":("ground energy scope",),"small-finite-scope-mutant":("TDL only, no finite energy claim",),"finite-claim-mutant":("TDL only, no finite energy claim",),"official-metadata-mutant":("official metadata match",),"p2-sign":("p2 probability",),"noncanonical-rational":("canonical rational","canonical rational","literal rational","literal rational","literal rational")}
    req(type(g["rejections"]) is dict and set(g["rejections"])==set(reasons),"complete specific negative receipt")
    for k,seq in reasons.items():
        observed=g["rejections"][k];req(type(observed) is list and len(observed)==len(seq) and all(type(x) is str and x in ((y,) if type(y) is str else y) for x,y in zip(observed,seq)),"negative receipt reason "+k)
    s=source(args.input);units(F(1,2),4,2)
    rows,tw=all_matrices();req(digest([rows,tw])==g["matrix_sha256"],"universal matrix match")
    guard();geo=geom(s);guard()
    u=fraction(s["U"]);p0=fraction(s["p0_lower"]);r=scalar(u,cut_count=len(rows),divisor=6)
    req(F(-1,2)-2*u==p0 and r["p110"]==p0/2,"prior p0 interpretation")
    gates={"NPT":r["new"]>=F(3,20),"gain":r["new"]-r["old"]>=F(1,10),"secondary_interpretation":r["p110"]>=F(23,100)}
    return {"mode":"target","status":"PASS" if all(gates.values()) else "NONWIN","claim_commit":s["claim_commit"],"input_sha256":args.input_sha256,"auth_sha256":args.auth_sha256,"prelock_sha256":expected["prelock_sha256"],"U":str(u),"p0_lower":str(p0),"endpoints":{k:str(v) for k,v in r.items()},"gain":str(r["new"]-r["old"]),"gates":gates,"matrix_rows":rows,"twirl":tw,"matrix_sha256":digest([rows,tw]),"geometry":geo}
if __name__=="__main__":
    ap=argparse.ArgumentParser(allow_abbrev=False);subp=ap.add_subparsers(dest="mode",required=True)
    subp.add_parser("generic",allow_abbrev=False);t=subp.add_parser("target",allow_abbrev=False)
    for k in ("input","input-sha256","auth","auth-sha256"):t.add_argument("--"+k,required=True)
    args=ap.parse_args();guard()
    emit(generic() if args.mode=="generic" else target(args))
