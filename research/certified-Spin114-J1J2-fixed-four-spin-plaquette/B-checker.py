import sys, json, hashlib, pathlib, csv, io, math, resource, time, os
from fractions import Fraction as F
from decimal import Decimal
from collections import Counter
T0=time.monotonic_ns(); C0=time.process_time_ns()
def ck(x,m='gate'):
    if not x: raise AssertionError(m)
def H(b): return hashlib.sha256(b).hexdigest()
def G(b): return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def enc(x): return json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=True).encode()
def sf(x): return str(F(x))
def read(p): return pathlib.Path(p).read_bytes()
B=pathlib.Path('Spin114-600-pinclosure-actual-20270101/B')
P=pathlib.Path('Spin118-native-ingress-20270101/B')
D=json.loads(sys.argv[1])
ck(D['claim_git']=='d8e89465bae6b6a78961a8d282f4c3956465e24e')
ck(D['rows_git']=='80030a8b84df4c394634b95725fb2f9affe08bce')
ck(D['upper_git']=='da09885947c75518d8124a6e37bfceb958b863ca')
ck(D['official_ref']=='05ae8fd7ab5a4e4baf336d4f658590397ecec1fc')
rows=list(csv.DictReader(io.StringIO(D['rows_csv'])))
ck(G(D['rows_csv'].encode())==D['rows_git'])
rows=[r for r in rows if r['instance'].startswith('J1J2/') and not r['instance'].startswith('J1J2/triangular')]
ck(len(rows)==48 and len({r['instance'] for r in rows})==48)
pins={r[0]:r[1] for r in D['official_pins']}
ck(len(pins)==48 and {r['instance'] for r in rows}==set(pins)==set(D['inc_lines']))
bf=read(B/'TARGET-FINAL.sha256');pf=read(P/'TARGET-FINAL.sha256')
ck(H(bf)=='fa4e2e3cbeea71fb83e7eb6edda1d4ed348a16f0b06af57ac7d60799fffe0839')
ck(H(pf)=='7faed3a55afb7999c5d8e7d8630a7c9e1ab03f9217a5df0a4d766c5a63a6257e')
def verify_manifest(root,raw):
    entries={}
    for l in raw.decode().splitlines():
        h,p=l.split('  '); ck(p not in entries and not p.startswith('/') and '..' not in p.split('/'))
        entries[p]=h
    for p,h in entries.items():ck(H(read(root/p))==h,'manifest '+p)
    return len(entries)
bfc=verify_manifest(B,bf); pfc=verify_manifest(P,pf)
braw=read(B/'TARGET.jsonl'); praw=read(B/'inputs/GRAPH-B.jsonl')
ck(H(braw)=='3315d2334192182d824dcbf988fc3aca7bf3daf7485be332cee03762c8bae6e8')
ck(H(praw)=='cbc479399906f9ad9c757a91df5369b03ea404fd0c96322895d9f5ac3aabf013')
ck(praw==read(P/'TARGET.jsonl'))
priorP=read(P/'inputs/PR20.patch')
ck(H(priorP)=='c3759e205a0821864937900ae25f7a6de38fccff3fbf4680b879291540abac82' and b'("J1J2", 40, "P"): ((6, 2), (-2, 6))' in priorP)
old={z['id']:z for z in map(json.loads,braw.splitlines()) if z.get('event')=='row'}
graphs={z['spec']['id']:z for z in map(json.loads,praw.splitlines()) if z.get('event')=='row'}
ck(len(old)==114 and len(graphs)==118)
# Exact one-spin and two-spin Pauli actions on supplied real integer amplitudes.
amp={tuple(map(int,s)):v for s,v in [('0110',2),('1001',2),('0011',-1),('0101',-1),('1010',-1),('1100',-1)]}
norm=sum(v*v for v in amp.values());ck(norm==12)
def act(bits,i,p):
    q=list(bits)
    if p=='Z':return bits,(-1 if bits[i] else 1),0
    q[i]=1-q[i]
    if p=='X':return tuple(q),1,0
    return tuple(q),0,(-1 if bits[i] else 1)
def expectation(ops):
    R=I=0
    for a0,v0 in amp.items():
        a=a0; r=1; im=0
        for i,p in ops:
            a,x,y=act(a,i,p); r,im=r*x-im*y,r*y+im*x
        v=v0*amp.get(a,0);R+=r*v; I+=im*v
    return (R,I)
one={(i,p):expectation([(i,p)]) for i in range(4) for p in 'XYZ'}
ck(all(v==(0,0) for v in one.values()))
pairs={}
for i in range(4):
    for j in range(i+1,4):
        pauli={p:expectation([(i,p),(j,p)]) for p in 'XYZ'}
        ck(all(im==0 for r,im in pauli.values()))
        n=sum(v[0] for v in pauli.values())
        sw=0
        for bits,v in amp.items():
            y=list(bits);y[i],y[j]=y[j],y[i];sw+=v*amp.get(tuple(y),0)
        ck(n==2*sw-norm,'swap identity')
        pairs[i,j]=(F(n,norm),pauli,sw)
# Quotient equality is tested in integer multiples of literal period vectors,
# not by trusting the earlier constructor's class enumeration.
def det(x,y):return x[0]*y[1]-x[1]*y[0]
def congruence(x,y,p,q):
    d=(x[0]-y[0],x[1]-y[1]); n=det(p,q)
    return det(d,q)%n==0 and det(p,d)%n==0
def canonical_graph(g,arc,z,spec,meta):
    iid=g['instance']; N=int(g['N'])
    if N==40:
        p,q=(6,2),(-2,6)
        ck(spec['P']==[[6,2],[-2,6]] and spec['reflect_Q']==[[2,6],[-6,2]],'literal period')
        # Direct integer reflection maps q0 to p and -q1 to q.
        ck((spec['reflect_Q'][0][1],spec['reflect_Q'][0][0])==p)
        ck((-spec['reflect_Q'][1][1],-spec['reflect_Q'][1][0])==q)
    else:
        Lx,Ly=(4,6) if N==24 else (math.isqrt(N),math.isqrt(N))
        ck(Lx*Ly==N)
        p,q=(Lx,0),(0,Ly)
    ck(det(p,q)==N and all(k%2==0 for k in p+q))
    hist=[tuple(a) for a in arc['proof']['representatives']];keys=arc['proof']['site_keys']
    ck(len(hist)==N==len(keys) and len({tuple(k) for k in keys})==N)
    if N==40:
        ck([[det(x,q)%N,det(p,x)%N] for x in hist]==keys)
    else:ck([list(x) for x in hist]==keys and all(0<=x[0]<p[0] and 0<=x[1]<q[1] for x in hist))
    def index(x):
        ix=[i for i,y in enumerate(hist) if congruence(x,y,p,q)]
        ck(len(ix)==1,'unique actual index '+iid);return ix[0]
    # Independent quotient census: breadth-first positive-axis shifts, use integer
    # congruence (not earlier chart ordering) to collapse vertices.
    seen=[(0,0)]; k=0
    while k<len(seen):
        x,y=seen[k];k+=1
        for u in ((x+1,y),(x,y+1)):
            if not any(congruence(u,v,p,q) for v in seen):seen.append(u);ck(len(seen)<=N)
    ck(len(seen)==N and len({index(x) for x in seen})==N)
    # Fixed 2x2 product tiling on even anchors; independent quotient traversal
    # on the even sublattice and explicit partition of all physical graph indices.
    anchors=[(0,0)];k=0
    while k<len(anchors):
        x,y=anchors[k];k+=1
        for u in ((x+2,y),(x,y+2)):
            if not any(congruence(u,v,p,q) for v in anchors):anchors.append(u);ck(len(anchors)<=N//4)
    ck(len(anchors)==N//4)
    loc=((0,0),(1,0),(0,1),(1,1)); tiling=[]; assigned={}
    for ai,(x,y) in enumerate(anchors):
        tile=[index((x+dx,y+dy)) for dx,dy in loc]
        ck(len(set(tile))==4)
        for k,i in enumerate(tile):ck(i not in assigned);assigned[i]=(ai,k)
        tiling.append(tile)
    ck(set(assigned)==set(range(N)))
    w=F(meta['params']['J2']); ck(w>0)
    expected=[]; famsets=[]
    for fam,W,steps in [('NN',F(1),((1,0),(0,1))),('NNN',w,((1,1),(1,-1)))]:
        edges=[]
        for x,y in seen:
            i=index((x,y))
            for dx,dy in steps:
                j=index((x+dx,y+dy));ck(i!=j);edges.append(tuple(sorted((i,j))))
        ck(len(edges)==2*N and len(set(edges))==len(edges),'literal no multigraph '+iid)
        ck(all(v==4 for v in Counter(k for e in edges for k in e).values()))
        famsets.append(set(edges))
        expected.extend([[fam,i,j,W.numerator,W.denominator] for i,j in sorted(edges)])
    ck(not(famsets[0]&famsets[1]))
    ck([sorted([list(x) for x in sorted(es)]) for es in famsets]==arc['proof']['edges'],'prior lower typed bonds '+iid)
    expected.sort(key=lambda x:(x[0],x[1],x[2]))
    ck(z['graph']=={'keys':keys,'edges':expected},'full literal weighted graph '+iid)
    ck(H(enc(z['graph']))==g['graph_sha256']==z['graph_sha256'])
    ck(len(expected)==int(g['edges'])==4*N)
    contractions=[];total=F(0);family={};counts=Counter()
    for fam,i,j,a,b in expected:
        ti,pi=assigned[i];tj,pj=assigned[j];inside=ti==tj
        v=pairs[tuple(sorted((pi,pj)))][0] if inside else F(0)
        qv=F(a,b)*v; total+=qv; family[fam]=family.get(fam,F(0))+qv
        counts[(fam,'inside' if inside else 'cross')]+=1
        contractions.append([fam,i,j,a,b,ti,pi,tj,pj,str(v),str(qv)])
    ck(sum(counts.values())==4*N)
    ck(all(counts[(fam,'inside')]==(N if fam=='NN' else N//2) for fam in ('NN','NNN')))
    incumbent=F(g['upper_SS_site']); incraw=F(g['upper_raw_Pauli_total'])
    ck(incraw==4*N*incumbent and F(z['upper_SS_site'])==incumbent and F(z['upper_total'])==incraw)
    line=D['inc_lines'][iid]; ck(len(line)==1)
    cs=[x.strip() for x in line[0].split('|')]
    ck(cs[1]==iid and F(cs[2].replace('−','-'))==incumbent and F(cs[3].replace('−','-'))==incraw)
    val=total/(4*N); gain=incumbent-val
    return dict(id=iid,N=N,periods=[p,q],source_git_blob=g['official_git_blob'],graph_sha256=g['graph_sha256'],source_sha256=spec['source_content_sha'],upper_raw_Pauli_total=str(total),upper_SS_site=str(val),incumbent_SS_site=str(incumbent),incumbent_raw_total=str(incraw),gain_SS_site=str(gain),disposition='strict' if gain>0 else 'tie' if gain==0 else 'miss',family_raw={k:str(v) for k,v in family.items()},counts={k[0]+'_'+k[1]:v for k,v in sorted(counts.items())},tiling=tiling,edge_contribution_sha256=H(enc(contractions)))
out=[]
for r in rows:
    iid=r['instance']; N=int(r['N']); b=read(B/'inputs/official-main'/f'{iid}.json'); p=read(B/'inputs/official-pin'/f'{iid}.json')
    ck(b==p and G(b)==r['official_git_blob']==pins[iid],'official twin '+iid)
    meta=json.loads(b,parse_float=Decimal)
    ck(meta['instance_id']==iid and meta['model']=='J1J2' and meta['n_sites']==N and meta['boundary']=='P' and meta['lattice']==('rectangular-4x6' if N==24 else 'square'))
    z=old[iid]; arc=graphs[iid]; spec=arc['spec']
    ck(z['source_git_blob']==spec['source_git_blob']==G(b) and z['source_content_sha256']==spec['source_content_sha']==H(b) and spec['source_bytes']==len(b))
    ck(spec['N']==N and spec['literal_J']=={'NN':'1','NNN':str(F(meta['params']['J2']))})
    ck(z['J']==spec['literal_J'])
    out.append(canonical_graph(r,arc,z,spec,meta))
ck(len(out)==48)
summary=dict(status='PASS-REPLAY',row_count=len(out),strict=sum(x['disposition']=='strict' for x in out),tie=sum(x['disposition']=='tie' for x in out),miss=sum(x['disposition']=='miss' for x in out),norm=norm,one_site={f'{i},{p}':v for (i,p),v in one.items()},two_site={f'{i},{j}':{'dot':str(v[0]),'Pauli_numerators':v[1],'swap_numerator':v[2]} for (i,j),v in pairs.items()},B_manifest_entries=bfc,prior_manifest_entries=pfc,claim_git=D['claim_git'],rows_git=D['rows_git'],upper_git=D['upper_git'],official_ref=D['official_ref'],official_count=len(pins),rows_sha256=H(enc(out)),cpu_affinity=sorted(os.sched_getaffinity(0)),cpu_ns=time.process_time_ns()-C0,wall_ns=time.monotonic_ns()-T0,peak_rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
print(json.dumps({'summary':summary,'rows':out},sort_keys=True,separators=(',',':')))
