import itertools,json,hashlib,struct,pathlib,math
from fractions import Fraction as F
P=pathlib.Path('../holstein_p6_strong_first_precision_author')
source=json.loads((P/'source.json').read_text(),parse_float=F)
assert source['params']['g']==F('1.41421356237')
G,D=141421356237,10**11
C,B=G**2,6*D**2
def compositions(r):
    # place four bars among r+4 stars+bars, lex ordering induced by bars
    for bars in itertools.combinations(range(r+4),4):
        edges=(-1,)+bars+(r+4,)
        yield tuple(edges[k+1]-edges[k]-1 for k in range(5))
rows=[v for r in range(20) for v in compositions(r)]
index={v:i for i,v in enumerate(rows)}
assert len(rows)==len(index)==42504
q0={}
for line in (P/'q.tsv').read_text().splitlines():
    i,*v,q=map(int,line.split()); v=tuple(v)
    assert v==rows[i] and i==len(q0)
    q0[v]=q
assert len(q0)==33649 and all(sum(v)<=18 for v in q0)
native={}
for line in (P/'native.tsv').read_text().splitlines():
    a,z=line.split(); native[int(a)]=float(z)
assert len(native)==33649 and set(native)==set(range(len(q0)))
assert next(x for x in native.values() if x)>0
assert abs(max(abs(x) for x in native.values())-1)<1e-12
def ties(x):
    a,b=x.as_integer_ratio()
    return (1 if a>=0 else -1)*((2*abs(a)+b)//(2*b))
assert all(q0[v]==ties(native[i]*1e12) for i,v in enumerate(rows[:len(q0)]))
fact=[math.factorial(x) for x in range(20)]
powers=[C**r*B**(19-r)*fact[19] for r in range(20)]
W={v:powers[sum(v)]//math.prod(fact[k] for k in v) for v in rows}
assert all(w>0 for w in W.values())
kin=(-2,-1,1,2,1,-1)
diag=lambda m,v:B*(sum(v)+kin[(m+sum((i+1)*t for i,t in enumerate(v)))%6])-C
adj={}
for v in rows:
    if sum(v)==19:continue
    for j in range(5):
        w=list(v); w[j]+=1; w=tuple(w)
        assert w in index and W[v]*C==W[w]*B*w[j]
        assert (v,w) not in adj
        adj[v,w]=j
assert len(adj)==168245
assert sum(sum(v)<18 for v,w in adj)==131670
for (v,w),j in adj.items():
    assert adj[v[::-1],w[::-1]]==4-j
assert all(W[v]==W[v[::-1]] and diag(1,v)==diag(5,v[::-1]) for v in rows)
def outward(x,up):
    z=x*10**12; n=-((-z.numerator)//z.denominator) if up else z.numerator//z.denominator
    return F(n,10**12)
def floatbin(lo,hi):
    b=struct.unpack('>I',struct.pack('>f',float((lo+hi)/2)))[0]
    v=lambda k:F(struct.unpack('>f',struct.pack('>I',k))[0])
    c=v(b);a=v(b-1);d=v(b+1); l=(min(a,d)+c)/2;r=(max(a,d)+c)/2
    return {'bits':hex(b),'value':str(c),'bin':[str(l),str(r)],'unique':lo>l and hi<r}
data={}; hs={}
for m in (1,5):
    q={v:q0.get(v if m==1 else v[::-1],0) for v in rows}
    # scatter both directions from each retained adjacent pair
    H={v:diag(m,v)*q[v] for v in rows}
    for (v,w),j in adj.items():
        H[v]-=C*q[w]
        H[w]-=B*w[j]*q[v]
    hs[m]=H
    N=sum(W[v]*q[v]**2 for v in rows); X=sum(W[v]*q[v]*H[v] for v in rows); Y=sum(W[v]*H[v]**2 for v in rows)
    leak=sum(W[v]*H[v]**2 for v in rows if sum(v)==19)
    assert N>0
    E=F(X,B*N); V=F(Y,B*B*N)-E*E; pole=F('-2.6')
    assert V>=0 and E<pole
    L=E-V/(pole-E);U=E
    lo,hi=outward(L,False),outward(U,True)
    data[str(m)]={'N':str(N),'X':str(X),'Y':str(Y),'leak':str(leak),'E':str(E),'V':str(V),'L':str(L),'U':str(U),'lo':str(lo),'hi':str(hi),'width':str(hi-lo),'gate':hi-lo<=F('1e-7'),'fp32':floatbin(lo,hi)}
    with open(f'm{m}-peer-full.tsv','w') as f:
        for i,v in enumerate(rows):
            f.write('\t'.join(map(str,(i,*v,W[v],q[v],H[v])))+'\n')
assert data['1']==data['5']
assert all(hs[1][v]==hs[5][v[::-1]] for v in rows)
l=F(data['1']['L'])-F('-3.000756231014'); u=F(data['1']['U'])-F('-3.000756231017'); lo,hi=outward(l,False),outward(u,True)
data['gap']={'L':str(l),'U':str(u),'lo':str(lo),'hi':str(hi),'width':str(hi-lo),'gate':hi-lo<=F('1e-7'),'fp32':floatbin(lo,hi)}
data['counts']={'M18':33649,'M19':42504,'exterior':8855,'allM19edges':len(adj),'allM18edges':sum(sum(v)<18 for v,w in adj)}
data['qSHA']=hashlib.sha256((P/'q.tsv').read_bytes()).hexdigest()
# write independent edges by index for complete author compare later
with open('peer-edges.tsv','w') as f:
    for (v,w),j in adj.items(): f.write(f'{index[v]}\t{index[w]}\t{j+1}\t{w[j]}\n')
pathlib.Path('independent-score.json').write_text(json.dumps(data,indent=2)+'\n')
print(json.dumps({k:{z:v[z] for z in ('lo','hi','width','gate','fp32')} for k,v in data.items() if k in ('1','5','gap')},indent=2))
