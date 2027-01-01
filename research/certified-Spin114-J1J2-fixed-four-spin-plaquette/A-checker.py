"""Independent Lane A exact fixed 4-spin plaquette transfer, read-only archived input."""
import csv, hashlib, io, itertools, json, os, resource, subprocess, time, re, gzip, base64
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
START=time.time_ns();CPU=min(os.sched_getaffinity(0));os.sched_setaffinity(0,{CPU});resource.setrlimit(resource.RLIMIT_CPU,(300,300))
ROOT=Path('Spin114-600-pinclosure-actual-20270101/A')
INDEX='qmbl-index-approved-20261231'
CLAIM='4a7bb1f6318dad73ade9351e528b9eb1ffc55794';CLAIM_BLOB='d8e89465bae6b6a78961a8d282f4c3956465e24e'
ROWS='80030a8b84df4c394634b95725fb2f9affe08bce';UP='da09885947c75518d8124a6e37bfceb958b863ca';LOW='75e7d67a48e442b6d6acbee36d7c83c2dd1d1c4e'
GRAPH='639e858574eb7bdd813d1d1deb1a501b4c4b083976434a72f95d61db35bb8441';TARGET='b68041958e2fdd84c1a6b2c43fe0c6fd103bca721d32b3af1c5d9cb3b714ab5a';FINAL='9d166d21292d9a2654b35b5d17d766b3d8acbb2d2380e1e6784b2daaf7b49a78'
def ck(x,m):
    if not x:raise ValueError(m)
def h(b):return hashlib.sha256(b).hexdigest()
def gh(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def enc(x):return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode()
def blob(g):
    b=subprocess.check_output(['git','-C',INDEX,'cat-file','blob',g],env={**os.environ,'GIT_NO_LAZY_FETCH':'1'})
    ck(gh(b)==g,'git blob '+g);return b
def rows(raw):
    out={}
    for line in raw.splitlines():
        r=json.loads(line)
        if r.get('id','').startswith('J1J2/'):
            ck(r['id'] not in out,'unique archived row');out[r['id']]=r
    return out
def det(u,v):return u[0]*v[1]-u[1]*v[0]
def quotient(v,P):
    d=abs(det(*P));return (det(v,P[1])%d,det(P[0],v)%d)
def ad(u,v):return u[0]+v[0],u[1]+v[1]
OFF=((0,0),(1,0),(0,1),(1,1))
Q={'0110':2,'1001':2,'0011':-1,'0101':-1,'1010':-1,'1100':-1}
NORM=sum(x*x for x in Q.values())
def flip(b,i):
    return b[:i]+str(1-int(b[i]))+b[i+1:]
def sign(b,i):return 1-2*int(b[i])
# Direct real Pauli X,Y,Z action on all sixteen basis strings; Y phase
# coefficient represented as real/i pair; YY contributes -sign_i sign_j.
single=[];pair={}
for i in range(4):
    x=sum(a*Q.get(flip(b,i),0) for b,a in Q.items())
    z=sum(a*a*sign(b,i) for b,a in Q.items())
    yi=sum(a*sign(b,i)*Q.get(flip(b,i),0) for b,a in Q.items())
    ck((x,yi,z)==(0,0,0),'one-site Pauli means');single.append([x,yi,z])
for i,j in itertools.combinations(range(4),2):
    xx=yy=zz=0
    for b,a in Q.items():
        c=flip(flip(b,i),j);v=a*Q.get(c,0)
        xx+=v;yy-=v*sign(b,i)*sign(b,j);zz+=a*a*sign(b,i)*sign(b,j)
    pair[i,j]=(xx,yy,zz)
ck(NORM>0 and all(sum(int(c) for c in b)==2 for b in Q),'local zero Sz')
# Total spin positive operator check S^2 = 3 + .5 sum_{i<j} sigma_i.sigma_j;
# vanishing expectation certifies singlet.
ck(F(3)+sum(F(sum(x),2*NORM) for x in pair.values())==0,'local exact singlet')
fr=(ROOT/'TARGET-FINAL.sha256').read_bytes();ck(h(fr)==FINAL,'actual A FINAL')
gb=(ROOT/'inputs/GRAPH-A.jsonl').read_bytes();tb=(ROOT/'TARGET.jsonl').read_bytes();ck(h(gb)==GRAPH and h(tb)==TARGET,'actual source streams')
ck((GRAPH+'  inputs/GRAPH-A.jsonl').encode() in fr.splitlines() and (TARGET+'  TARGET.jsonl').encode() in fr.splitlines(),'source stream at actual FINAL')
audit=Path('/tmp/spin114-plaquette-postclaim-audit.json').read_bytes();ck(h(audit)=='d59c390c1804af2043503c601f397ae9ea1d7b58f0afc53b2756d2ea34d86d5f','actual postclaim audit');aud=json.loads(audit);ck(aud['claim_commit']==CLAIM and aud['claim_blob']==CLAIM_BLOB and aud['frozen_roster_blob']==ROWS and aud['active_upper_blob']==UP and aud['lower_blob']==LOW,'postclaim exact identities')
raws=rows(gb);norms=rows(tb);rb,ub,lb=blob(ROWS),blob(UP),blob(LOW)
roster=[r for r in csv.DictReader(io.StringIO(rb.decode())) if r['instance'].startswith('J1J2/') and not r['instance'].startswith('J1J2/triangular')]
ck(len(roster)==48 and len({r['instance'] for r in roster})==48,'fixed 48')
targetids={r['instance'] for r in roster}
ck(not targetids&{'J1J2/square_16_P_'+x for x in ('0.25','0.5','0.55','0.65','0.8')},'stronger excluded P16')
low={}
for r in csv.DictReader(io.StringIO(lb.decode())):
    if r['instance'] in targetids:
        ck(r['instance'] not in low,'unique active lower');low[r['instance']]=r
upper={i:[] for i in targetids}
for line in ub.decode().splitlines():
    if not line.startswith('| J1J2/'):continue
    cols=[p.strip() for p in line.split('|')[1:-1]]
    label=cols[0];i=label.removesuffix(' historical')
    if i in targetids:
        # For these fixed 48 exact registered rows, require ordinary exact tokens;
        # never infer from prose or printed nominal comparator.
        p=F(cols[1].replace('−','-').split()[0]);t=F(cols[2].replace('−','-').split()[0])
        upper[i].append((p,t,h((line+'\n').encode())))
ck(set(low)==targetids and all(upper.values()),'current incumbent coverage')
results=[];edge_records=[]
for rr in roster:
    ident=rr['instance'];r=raws[ident];a=norms[ident];n=int(rr['N']);g=r['graph'];coords=list(map(tuple,g['coords']))
    ck(r['N']==a['N']==n and len(coords)==n and len(set(coords))==n and r['boundary']=='P' and r['model']=='J1J2','raw literal roster')
    main=(ROOT/'inputs/official-main'/(ident+'.json')).read_bytes();pin=(ROOT/'inputs/official-pin'/(ident+'.json')).read_bytes()
    ck(main==pin and gh(main)==rr['official_git_blob']==r['source_sha']==a['source_git_blob'] and h(main)==a['source_content_sha256'],'exact official twin/source')
    meta=json.loads(main,parse_float=Decimal)
    ck(meta['instance_id']==ident and meta['model']=='J1J2' and meta['n_sites']==n and meta['boundary']=='P','official identity')
    w=F(meta['params']['J2'])
    ck(r['J']==a['J']=={'NN':'1','NNN':str(w)},'literal couplings')
    if n==40:
        P=((6,2),(-2,6));ck(g['geometry']=={'kind':'square','periods':[list(v) for v in P]},'tilted P40 provenance')
        def key(v):return quotient(v,P)
        ck(meta['lattice']=='square','tilted square')
    else:
        W,L={16:(4,4),24:(4,6),36:(6,6)}[n];P=((W,0),(0,L))
        ck(g['geometry']=={'kind':'rectangle','boundary':'P','width':W,'length':L} and set(coords)==set(itertools.product(range(W),range(L))),'rectangle provenance')
        def key(v):return v[0]%W,v[1]%L
    ck(abs(det(*P))==n and all(c%2==0 for v in P for c in v),'even quotient tile periods')
    keys=[key(v) for v in coords];ck(keys==[tuple(v) for v in g['keys']] and keys==sorted(set(keys)),'canonical raw key census')
    idx={v:i for i,v in enumerate(keys)}
    canonical=[];all_edges=set()
    fam={'NN':((1,0),(-1,0),(0,1),(0,-1)),'NNN':((1,1),(1,-1),(-1,1),(-1,-1))}
    for typ,moves in fam.items():
        expected=set()
        for i,v in enumerate(coords):
            hits=[idx[key(ad(v,d))] for d in moves]
            ck(len(set(hits))==4 and i not in hits,'full literal neighbors')
            expected.update(tuple(sorted((i,j))) for j in hits)
        observed=list(map(tuple,g['edges'][typ]))
        ck(observed==sorted(expected) and len(expected)==2*n and not(all_edges&expected),'full literal undirected bond census')
        all_edges|=expected
        deg=[0]*n;seams=[]
        for i,j in observed:
            deg[i]+=1;deg[j]+=1
            hit=[ad(coords[i],d) for d in moves if key(ad(coords[i],d))==keys[j]]
            ck(len(hit)==1,'unique periodic edge image')
            if hit[0]!=coords[j]:seams.append((i,j))
            k=F(1) if typ=='NN' else w
            canonical.append([typ,i,j,k.numerator,k.denominator])
        ck(deg==g['degrees'][typ]==[4]*n and seams==[tuple(e) for e in g['seams'][typ]],'degree and raw seam')
    canonical.sort();ng={'keys':[list(v) for v in keys],'edges':canonical}
    ck(ng==a['graph'] and h(enc(ng))==a['graph_sha256']==rr['graph_sha256'] and a['source_graph_stream_sha256']==GRAPH,'canonical graph archive match')
    ck(len(canonical)==int(rr['edges'])==4*n and F(a['upper_total'])==F(rr['upper_raw_Pauli_total']) and F(a['upper_SS_site'])==F(rr['upper_SS_site']),'previous Spin114 exact row')
    coarse=tuple(tuple(z//2 for z in v) for v in P);tiles={};site={}
    for i,(x,y) in enumerate(coords):
        off=(x%2,y%2);tile=quotient(((x-off[0])//2,(y-off[1])//2),coarse);q=OFF.index(off)
        ck(q not in tiles.setdefault(tile,{}),'tile coordinate injection')
        tiles[tile][q]=i;site[i]=(tile,q)
    ck(len(tiles)==n//4 and all(set(v)==set(range(4)) for v in tiles.values()),'complete disjoint tile partition')
    count={typ:{'inside':0,'outside':0} for typ in fam};tot={typ:F(0) for typ in fam};localpairs={k:0 for k in pair};records=[]
    for typ,i,j,num,den in canonical:
        ti,qi=site[i];tj,qj=site[j];same=ti==tj
        if same:
            ck(qi!=qj,'distinct local pair')
            p=tuple(sorted((qi,qj)));localpairs[p]+=1;z=F(sum(pair[p]),NORM);count[typ]['inside']+=1
            ck((sum(abs(x-y) for x,y in zip(OFF[qi],OFF[qj]))==(1 if typ=='NN' else 2)),'correct local bond family')
        else:
            ck(single[qi]==single[qj]==[0,0,0],'factorized external zero')
            z=F(0);count[typ]['outside']+=1
        term=F(num,den)*z;tot[typ]+=term;records.append([typ,i,j,list(ti),qi,list(tj),qj,'inside' if same else 'outside',str(z),str(term)])
    ck(all(v==n//4 for v in localpairs.values()) and len(records)==4*n,'full tile pair census')
    ck(count=={'NN':{'inside':n,'outside':n},'NNN':{'inside':n//2,'outside':3*n//2}},'canonical per-family tile count')
    E=sum(tot.values());phys=E/(4*n)
    current=upper[ident];ck(all(t==p*4*n for p,t,_ in current),'compatible incumbent raw scale')
    incumbent=min(p for p,_,_ in current);ck(incumbent<=F(rr['upper_SS_site']),'no weaker incumbent substituted')
    lo=low[ident];L=F(lo['physical_lower_exact']);ck(F(lo['storage_per_physical_factor'])==4*n and F(lo['storage_total_lower_exact'])==L*4*n,'active lower normalization')
    ck(L<=phys and L<=incumbent,'no lower-upper inversion')
    result=dict(instance=ident,N=n,official_git=gh(main),official_sha=h(main),graph_sha=h(enc(ng)),periods=[list(v) for v in P],tiles=[[list(k),[v[i] for i in range(4)]] for k,v in sorted(tiles.items())],counts=count,local_pair_counts={str(k):v for k,v in localpairs.items()},family_raw={k:str(v) for k,v in tot.items()},raw_Pauli_total=str(E),raw_Pauli_site=str(E/n),physical_SS_site=str(phys),factor=4*n,prior_Spin114=rr['upper_SS_site'],current_incumbent=str(incumbent),incumbent_rows=[[str(p),str(t),hh] for p,t,hh in current],active_lower=str(L),gain=str(incumbent-phys),status='STRICT-IMPROVEMENT' if phys<incumbent else 'TIE' if phys==incumbent else 'NONWIN',edge_sha=h(enc(records)))
    results.append(result);edge_records.append(dict(instance=ident,edges=records))
print(json.dumps(dict(claim=CLAIM,claim_blob=CLAIM_BLOB,archive_graph_sha=GRAPH,archive_target_sha=TARGET,archive_final_sha=FINAL,rows_git=ROWS,upper_git=UP,lower_git=LOW,rows_sha=h(rb),upper_sha=h(ub),lower_sha=h(lb),q=Q,norm=NORM,single_numerators=single,pair_numerators={str(k):v for k,v in pair.items()},results=results,edge_records_sha=h(enc(edge_records)),postclaim_audit_sha=h(audit),CPU=CPU,wall_ns=time.time_ns()-START,cpu_ns=time.process_time_ns(),RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),sort_keys=True,separators=(',',':')))
print(base64.b64encode(gzip.compress(enc(edge_records),mtime=0)).decode('ascii'))
