"""Optional deterministic proposal generator. Only the archived integers are certified."""
from verify import graphs,check,masks
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
import base64,json,sys,gzip,itertools

def tilted(n,adj,signs):
    # Sweep connected regions, using balanced cuts. Site-number tie breaks
    # are intentional and have no bearing on the exact energy calculation.
    best=-1
    for start in range(n):
        def region(pool,center,size):
            cur={center}
            for i in range(size-1):
                want=signs[center]*(-1)**(i+1)
                cand=[v for v in pool-cur if signs[v]==want]
                cur.add(max(cand,key=lambda v:(len(adj[v]&cur),len(adj[v]&pool),-v)))
            return cur
        pool=set(range(n))
        a=region(pool,start,14)
        rest=pool-a
        for j in sorted(rest):
            b=region(rest,j,n-26)
            groups=[a,b,rest-b]
            score=sum(len(adj[i]&g) for g in groups for i in g)
            if score>best:
                best=score
                pieces=list(map(sorted,groups))
    return pieces

def partition(name,n,adj,signs):
    if '/square_' in name: return tilted(n,adj,signs)
    A,B=map(int,name.split('-')[1].split('_')[0].split('x'))
    rows=[4]*(A//4) if A%4==0 else [3,3]+[4]*((A-6)//4)
    pieces=[];r=0
    for h in rows:
        for c in range(0,B,4):
            block=[(r+i)*B+c+j for i in range(h) for j in range(4)]
            if signs[block[0]]<0: block=[(r+i)*B+c+j for i in range(h) for j in reversed(range(4))]
            pieces.append(block)
        r+=h
    return pieces

def trial(signs,inside,ext):
    k=len(signs)
    states=np.array(masks(k),dtype=int)
    z=1-2*((states[:,None]>>np.arange(k))&1)
    field=0.81*np.array(ext)*signs
    diag=-(z@field)
    off=[]
    for i,j in inside:
        diag+=z[:,i]*z[:,j]
        unlike=np.nonzero(z[:,i]!=z[:,j])[0]
        off.append((unlike,np.searchsorted(states,states[unlike]^(1<<i)^(1<<j))))
    rows,cols=(np.concatenate(a) for a in zip(*off))
    H=sp.diags(diag)+sp.csr_matrix((np.full(len(rows),2.),(rows,cols)),shape=(len(states),)*2)
    v0=(z@signs==k).astype(float)
    _,e=eigsh(H,k=1,which='SA',tol=1e-11,v0=v0)
    vec=e[:,0]
    if vec@v0<0: vec=-vec
    return np.rint(vec*10**7).astype(int).tolist()

def propose(index):
    vectors={};blocks={};cache={}
    for name,(n,edges,adj,signs) in graphs(index).items():
        blocks[name]=[]
        for block in partition(name,n,adj,signs):
            side=tuple(signs[x] for x in block)
            check(sum(side)==0)
            k=len(block)
            inside=tuple((i,j) for i,j in itertools.combinations(range(k),2) if block[j] in adj[block[i]])
            ext=tuple(len(adj[x]-set(block)) for x in block)
            key=side,inside,ext
            if key not in cache:
                tag='v'+str(len(cache))
                vectors[tag]=trial(np.array(side),inside,ext)
                print(tag,len(vectors[tag]),len(inside),sum(ext),name,flush=True)
                cache[key]=tag
            blocks[name].append([cache[key],block])
    data=json.dumps(dict(vectors=vectors,blocks=blocks),separators=(',',':')).encode()
    archive=gzip.compress(data,mtime=0)
    open('witness.json.gz','wb').write(archive)
    open('witness.json.gz.b64','wb').write(base64.encodebytes(archive))

if __name__=='__main__':
    propose(sys.argv[1])
