import itertools,json,hashlib,struct,pathlib,math
from fractions import Fraction as F
from collections import Counter
P=pathlib.Path('../holstein_p4_spinful_precision_author')
def outward(x,up):
    y=x*10**12
    n=-((-y.numerator)//y.denominator) if up else y.numerator//y.denominator
    return F(n,10**12)
def floatbin(lo,hi):
    assert lo<=hi
    b=struct.unpack('>I',struct.pack('>f',float((lo+hi)/2)))[0]
    v=lambda n:F(struct.unpack('>f',struct.pack('>I',n))[0])
    c=v(b); a=v(b-1); d=v(b+1)
    l=(min(a,d)+c)/2; r=(max(a,d)+c)/2
    return {'bits':hex(b),'value':str(c),'bin':[str(l),str(r)],'unique':lo>l and hi<r}
def ties(x):
    a,b=x.as_integer_ratio()
    return (1 if a>=0 else -1)*((2*abs(a)+b)//(2*b))
def mask(n): return [x for x in range(16) if x.bit_count()==n]
def mom(e):return sum(i%4 for i in range(8) if e>>i&1)%4
def kinetic(e):return sum((-2,0,2,0)[i%4] for i in range(8) if e>>i&1)
def car(e,k,j):
    assert e>>k&1 and not e>>j&1 and k!=j
    # for c†_j c_k parity of occupied strictly between two orbitals
    between=((1<<max(k,j))-1)^((1<<(min(k,j)+1))-1)
    return e^((1<<k)|(1<<j)), (1 if (e&between).bit_count()%2 else -1) # overall minus coupling
res={}
for name,nu,nd,K in [('ground',2,2,0),('singlet',2,2,2),('triplet',3,1,0)]:
    em=[u|(d<<4) for u in mask(nu) for d in mask(nd)]
    table={k:[e for e in em if mom(e)==k] for k in range(4)}
    rows=[]
    for r in range(20):
      for x in range(r+1):
       for y in range(r-x+1):
        z=r-x-y
        for e in table[(K-x-2*y-3*z)%4]: rows.append((e,x,y,z))
    ident={w:i for i,w in enumerate(rows)}
    assert len(ident)==len(rows)
    raw={}
    for line in (P/(name+'-q.tsv')).read_text().splitlines():
      i,e,x,y,z,q=map(int,line.split())
      assert (e,x,y,z)==rows[i]
      assert i==len(raw)
      raw[(e,x,y,z)]=q
    assert len(raw)==sum(sum(w[1:])<=18 for w in rows)
    native={}
    for line in (P/(name+'-native.tsv')).read_text().splitlines():
      a,b=line.split(); native[int(a)]=float(b)
    assert set(native)==set(range(len(raw)))
    assert abs(max(abs(x) for x in native.values())-1)<1e-12
    assert next(x for x in native.values() if x)>0
    for i,w in enumerate(rows[:len(raw)]):
      assert raw[w]==ties(native[i]*1e12)
    q={w:raw.get(w,0) for w in rows}
    W={w:math.factorial(19)//math.prod(math.factorial(v) for v in w[1:]) for w in rows}
    H={}; tally=Counter(); directed={}
    for w in rows:
      e,*ph=w; r=sum(ph)
      h=(4*r+kinetic(e)-4)*q[w]
      for j in range(8):
        if not e>>j&1: continue
        sp=j//4; k=j%4
        for p in range(1,4):
          for direction in (-1,1):
            # target row -> source predecessor direction in phonons; electron momentum change opposite sign.
            if direction==-1 and ph[p-1]==0 or direction==1 and r==19: continue
            srcj=sp*4+(k-direction*p)%4
            if e>>srcj&1: continue
            eg,s=car(e,j,srcj)
            pp=ph.copy(); pp[p-1]+=direction
            source=(eg,*pp)
            assert source in ident and mom(eg)+sum((i+1)*v for i,v in enumerate(pp))==K or source in ident and (mom(eg)+sum((i+1)*v for i,v in enumerate(pp)))%4==K
            coeff=s*(ph[p-1] if direction==-1 else 1)
            assert (w,source) not in directed
            directed[(w,source)]=coeff
            tally[(direction,s)]+=1
            h+=coeff*q[source]
      H[w]=h
    for (w,v),a in directed.items():
      assert directed.get((v,w)) is not None and W[w]*a==W[v]*directed[v,w]
    N=sum(W[w]*q[w]**2 for w in rows)
    X=sum(W[w]*q[w]*H[w] for w in rows)
    Y=sum(W[w]*H[w]**2 for w in rows)
    leak=sum(W[w]*H[w]**2 for w in rows if sum(w[1:])==19)
    assert N>0
    E=F(X,N); V=F(Y,N)-E*E
    beta=F('-8.5' if name=='triplet' else '-10.150')
    assert E<beta and V>=0
    L=E-V/(beta-E); U=E
    lo,hi=outward(L,False),outward(U,True)
    s={'N':N,'X':X,'Y':Y,'leak':leak,'M18':len(raw),'M19':len(rows),'exterior':len(rows)-len(raw),'directed':len(directed),'positiveUp':tally[(-1,1)],'negativeUp':tally[(-1,-1)],'positiveDown':tally[(1,1)],'negativeDown':tally[(1,-1)],'E':str(E),'V':str(V),'beta':str(beta),'L':str(L),'U':str(U),'lo':str(lo),'hi':str(hi),'width':str(hi-lo),'gate':hi-lo<=F('1e-7'),'fp32':floatbin(lo,hi)}
    res[name]=s
    pathlib.Path(name+'-peer-full.tsv').write_text(''.join(f'{i}\t{e}\t{x}\t{y}\t{z}\t{W[(e,x,y,z)]}\t{q[(e,x,y,z)]}\t{H[(e,x,y,z)]}\n' for i,(e,x,y,z) in enumerate(rows)))
    pathlib.Path(name+'-peer-directed.tsv').write_text(''.join(f'{ident[w]}\t{ident[v]}\t{val}\n' for (w,v),val in sorted(directed.items(),key=lambda z:(ident[z[0][0]],ident[z[0][1]]))))
for k in ('singlet','triplet'):
    L=F(res[k]['L'])-F(res['ground']['U']); U=F(res[k]['U'])-F(res['ground']['L'])
    lo,hi=outward(L,False),outward(U,True)
    res[k+'Gap']={'L':str(L),'U':str(U),'lo':str(lo),'hi':str(hi),'width':str(hi-lo),'gate':hi-lo<=F('1e-7'),'fp32':floatbin(lo,hi)}
res['qHashes']={k:hashlib.sha256((P/(k+'-q.tsv')).read_bytes()).hexdigest() for k in ('ground','singlet','triplet')}
pathlib.Path('independent-score.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
