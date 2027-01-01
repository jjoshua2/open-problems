"""Exact Pauli contraction for products of zero-magnetization patches."""
import base64, csv, gzip, hashlib, io, json, sys, tarfile
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path

def check(p):
    if not p: raise ValueError("graph, witness, or inequality mismatch")

def graphs(index):
    src=Path(index)/'research/certified-Spin114-fixed-product-dimer-uppers'
    tab=(src/'ROWS.csv').read_bytes()
    check(hashlib.sha256(tab).hexdigest()=='3aa4f13f9ea81a60346a97bb9cbdef858bc5dc8d617e883107133c78bea1b540')
    ref={r['instance']:r for r in csv.DictReader(tab.decode().splitlines())
         if r['instance'].startswith(('Heisenberg/rectangular-','Heisenberg/square_'))}
    data=b''.join(p.read_bytes() for p in sorted(src.glob('proof.tar.gz.part-*')))
    check(hashlib.sha256(data).hexdigest()=='932a305871024055bb6658bdfc5b00c2fbe5d5943e259706b76d35d08e8d0cf7')
    result={}
    with tarfile.open(fileobj=io.BytesIO(data)) as arc:
        for line in arc.extractfile('Spin114-600-pinclosure-actual-20270101/A/TARGET.jsonl'):
            a=json.loads(line)
            name=a.get('id')
            if name not in ref: continue
            row=ref[name]
            digest=hashlib.sha256(json.dumps(a['graph'],sort_keys=True,separators=(',',':')).encode()).hexdigest()
            check(digest==row['graph_sha256'] and a['source_git_blob']==row['official_git_blob'])
            n=a['N']; adj=[set() for _ in range(n)]; edges=[]
            for tag,i,j,u,v in a['graph']['edges']:
                check(tag=='NN' and u==v==1 and 0<=i<j<n and j not in adj[i])
                adj[i].add(j); adj[j].add(i); edges.append((i,j))
            check(n==int(row['N']) and len(edges)==int(row['edges'])==-F(row['upper_raw_Pauli_total']))
            signs=[0]*n; signs[0]=1; todo=[0]
            while todo:
                i=todo.pop()
                for j in adj[i]:
                    if signs[j]==0: signs[j]=-signs[i];todo.append(j)
                    check(signs[j]==-signs[i])
            check(0 not in signs and sum(signs)==0)
            result[name]=(n,edges,adj,signs)
    check(len(result)==14)
    return result

def masks(k):
    return [x for x in range(1<<k) if 2*x.bit_count()==k]

def contract(vectors,blocks,n,edges):
    @lru_cache(None)
    def local(label,k,inside):
        a=vectors[label]
        basis=masks(k)
        check(len(a)==len(basis) and all(type(x)==int for x in a))
        v=dict(zip(basis,a)); D=sum(x*x for x in a); check(D>0)
        z=[0]*k; E=0
        for x,w in v.items():
            for i in range(k): z[i]+=w*w*(1-2*((x>>i)&1))
            for i,j in inside:
                if ((x>>i)^(x>>j))&1: E+=w*(2*v[x^(1<<i)^(1<<j)]-w)
                else: E+=w*w
        return F(E,D),[F(x,D) for x in z]
    where={}
    for b,(label,sites) in enumerate(blocks):
        for i,x in enumerate(sites):
            check(x not in where and type(x)==int)
            where[x]=(b,i)
    check(set(where)==set(range(n)))
    inside=[[] for _ in blocks]; outside=[]
    for x,y in edges:
        b,i=where[x]; c,j=where[y]
        if b==c: inside[b].append(tuple(sorted([i,j])))
        else: outside.append((x,y))
    total=F(); z={}
    for b,(label,sites) in enumerate(blocks):
        e,m=local(label,len(sites),tuple(sorted(inside[b])))
        total+=e; z.update(zip(sites,m))
    return total+sum(z[x]*z[y] for x,y in outside)

def run(index):
    W=json.loads(gzip.decompress(base64.b64decode(Path(__file__).with_name('witness.json.gz.b64').read_bytes())))
    data=graphs(index)
    check(data.keys()==W['blocks'].keys())
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('instance raw_upper site_upper dimer_raw old_raw'.split())
    for name,(n,edges,adj,signs) in data.items():
        U=contract(W['vectors'],W['blocks'][name],n,edges)
        D=n//2; M=len(edges)
        dimer=-M-F(D*D,M-D)
        check(-3*M<U<dimer<-M)
        out.writerow([name,U,U/(4*n),dimer,-M])

if __name__=='__main__':
    run(sys.argv[1])
