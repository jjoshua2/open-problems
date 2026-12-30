import itertools,json,hashlib,struct,pathlib,sys
from fractions import Fraction as F
from collections import deque,Counter
P=pathlib.Path('../j1j2_p16_j055_precision_author')
# Source site label convention x+4y; group invariant under coordinate exchange for A1,
# and global sign convention for B1 unchanged for representatives because same generators.
words=[sum(1<<i for i in c) for c in itertools.combinations(range(16),8)]
words.sort()
I=set(words)
xy=lambda i:(i%4,i//4)
maps=[lambda x,y:((x+1)%4,y),lambda x,y:(x,(y+1)%4),lambda x,y:((-x)%4,y),lambda x,y:(x,(-y)%4),lambda x,y:(y,x)]
perm=[[1<<(a+4*b) for a,b in [f(*xy(i)) for i in range(16)]] for f in maps]
def permword(w,p):
    return sum(p[i] for i in range(16) if (w>>i)&1)
actions={w:tuple(permword(w,p) for p in perm)+(w^65535,) for w in words}
edges=[]
for i,j in itertools.combinations(range(16),2):
    a,b=xy(i); c,d=xy(j)
    dx=min((a-c)%4,(c-a)%4); dy=min((b-d)%4,(d-b)%4)
    if (dx,dy) in ((1,0),(0,1)): edges.append((i,j,20))
    elif (dx,dy)==(1,1): edges.append((i,j,11))
assert Counter(z for a,b,z in edges)=={20:32,11:32}
def rounding(x):
    a,b=x.as_integer_ratio()
    return (1 if a>=0 else -1)*((2*abs(a)+b)//(2*b))
def outward(x,up):
    v=x*10**12
    n=-((-v.numerator)//v.denominator) if up else v.numerator//v.denominator
    return F(n,10**12)
def fmt(x):
    return str(x)
def decimal(x):
    return f'{float(x):.16g}'
def binary32_interval(lo,hi):
    assert lo<=hi
    f=float((lo+hi)/2)
    bits=struct.unpack('>I',struct.pack('>f',f))[0]
    val=lambda z:F(struct.unpack('>f',struct.pack('>I',z))[0])
    c=val(bits); a=val(bits-1); b=val(bits+1)
    l=(min(a,b)+c)/2; r=(max(a,b)+c)/2
    even=(bits&1)==0
    return {'bits':hex(bits),'value':str(c),'bin':[str(l),str(r)],'unique':(lo>l or even and lo==l) and (hi<r or even and hi==r)}
s={}
for sector in ('A1','B1'):
    syms=(1,1,1,1,1 if sector=='A1' else -1,1)
    raw={}; omap={}; repmetrics={}
    q={int(a):int(b) for a,b in (line.split() for line in (P/(sector+'-q.tsv')).read_text().splitlines())}
    native={int(a):float(b) for a,b in (line.split() for line in (P/(sector+'-native.tsv')).read_text().splitlines())}
    assert q.keys()==native.keys()
    assert max(abs(x) for x in native.values())==1.0
    assert next(x for x in native.values() if x)!=0
    # exact binary64 scaled integer quantization (scaled operation performed in binary64 as prereg).
    assert all(q[k]==rounding(v*1e12) for k,v in native.items())
    for w in words:
        if w in raw: continue
        comp={w:1}; queue=deque([w]); conflict=False
        while queue:
            u=queue.popleft()
            for v,c in zip(actions[u],syms):
                val=comp[u]*c
                if v not in comp: comp[v]=val; queue.append(v)
                elif comp[v]!=val: conflict=True
        assert w==min(comp) and not set(comp)&raw.keys()
        if not conflict:
            repmetrics[w]=len(comp); assert w in q
        for u,si in comp.items():
            raw[u]=0 if conflict else si*q[w]
            omap[u]=(w,0 if conflict else si)
    assert q.keys()==repmetrics.keys() and len(repmetrics)==(107 if sector=='A1' else 92)
    assert len(raw)==12870
    def apply(w):
        # direct physical raw Pauli H20 == H80 physical; use pair unlike swap.
        d=0; off=0; r=raw[w]; nf=0
        for i,j,z in edges:
            if ((w>>i)^(w>>j))&1:
                d-=z
                off+=2*z*raw[w^((1<<i)|(1<<j))]
                nf+=1
            else: d+=z
        return d*r+off,nf
    HN={w:apply(w) for w in words}
    h={w:HN[w][0] for w in words}
    assert all(raw[v]==c*raw[w] and h[v]==c*h[w] for w in words for v,c in zip(actions[w],syms))
    N=sum(r*r for r in raw.values()); X=sum(raw[w]*h[w] for w in words); Y=sum(x*x for x in h.values())
    assert N>0
    E=F(X,80*N); V=F(Y,6400*N)-E*E
    assert V>=0
    beta=F('-8.214' if sector=='A1' else '-8.193')
    assert E<beta
    L=E-V/(beta-E); U=E
    lo,hi=outward(L,False),outward(U,True)
    assert L<=U
    (pathlib.Path(sector+'-peer-full.tsv')).write_text(''.join(f'{w}\t{raw[w]}\t{h[w]}\n' for w in words))
    (pathlib.Path(sector+'-peer-orbits.tsv')).write_text(''.join(f'{w}\t{*omap[w],}\n' for w in words))
    s[sector]={'raw':raw,'H':h,'N':N,'X':X,'Y':Y,'E':E,'V':V,'L':L,'U':U,'lo':lo,'hi':hi,'beta':beta,'dim':len(q),'words':len(words),'visits':sum(n for h,n in HN.values()),'zeroRows':sum(1 for w in words if omap[w][1]==0)}
a,b=s['A1'],s['B1']
assert sum(a['raw'][w]*b['raw'][w] for w in words)==0
assert sum(a['raw'][w]*b['H'][w] for w in words)==0
assert sum(a['H'][w]*b['raw'][w] for w in words)==0
report={}
for sector in s:
    r=s[sector]
    report[sector]={k:str(v) if isinstance(v,F) else v for k,v in r.items() if k not in ('raw','H')}
    report[sector]['exactRawWidth']=str(4*(r['U']-r['L']))
    report[sector]['outwardRawWidth']=str(4*(r['hi']-r['lo']))
    report[sector]['rawWidthGate']=4*(r['hi']-r['lo'])<=F('1e-7')
    report[sector]['float32']=binary32_interval(4*r['lo'],4*r['hi'])
gl=b['L']-a['U']; gu=b['U']-a['L']; lo=outward(gl,False); hi=outward(gu,True)
report['gap']={'L':str(gl),'U':str(gu),'lo':str(lo),'hi':str(hi),'exactRawWidth':str(4*(gu-gl)),'outwardRawWidth':str(4*(hi-lo)),'rawWidthGate':4*(hi-lo)<=F('1e-7'),'float32':binary32_interval(4*lo,4*hi)}
report['sourceGitBlob']='eb29e0fec54e52b23b789d5a58da52f2e6093906'
report['candidateHashes']={x:hashlib.sha256((P/(x+'-q.tsv')).read_bytes()).hexdigest() for x in ('A1','B1')}
report['allCharacters']=2*len(words)*6
report['crossZero']=True
pathlib.Path('independent-score.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
