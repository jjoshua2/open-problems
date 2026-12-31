import itertools,hashlib,math,json
from fractions import Fraction
from collections import Counter
from pathlib import Path
src=Path('source.json').read_bytes()
assert hashlib.sha1(f'blob {len(src)}\0'.encode()+src).hexdigest()=='d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c'
data=json.loads(src); assert (data['model'],data['n_sites'],data['boundary'],data['params']['Nf'],data['params']['V'])==('tV',16,'P',5,10)
gray=[0,1,3,2]
to_gray=[gray[x]+4*gray[y] for y in range(4) for x in range(4)]
from_gray={g:s for s,g in enumerate(to_gray)}
edges=sorted({tuple(sorted((y*4+x,((y+dy)%4)*4+(x+dx)%4))) for y in range(4) for x in range(4) for dx,dy in [(1,0),(0,1)]})
assert len(edges)==32 and {tuple(sorted((to_gray[i],to_gray[j]))) for i,j in edges}=={tuple(sorted((x,x^(1<<b)))) for x in range(16) for b in range(4)}
masks=[m for m in range(1<<16) if m.bit_count()==7]
assert len(masks)==11440
def apply(m,p):
    occ=[p[i] for i in range(16) if m>>i&1]
    sign=(-1)**sum(occ[i]>occ[j] for i in range(len(occ)) for j in range(i+1,len(occ)))
    return sum(1<<i for i in occ),sign
def move(m,a,b):
    if bool(m>>a&1)==bool(m>>b&1): return None
    if not m>>a&1: a,b=b,a
    s=(-1)**((m&((1<<a)-1)).bit_count())
    m1=m^(1<<a); s*=(-1)**((m1&((1<<b)-1)).bit_count())
    return m1^(1<<b),-s
rows={}
dcount=hops=0
for m in masks:
    row=Counter(); doub=sum(bool(m>>a&1) and bool(m>>b&1) for a,b in edges)
    row[m]=10*doub
    for a,b in edges:
        r=move(m,a,b)
        if r is not None: row[r[0]]+=r[1]; hops+=1
    rows[m]=row;dcount+=doub
assert (hops,dcount)==(192192,64064)
for m,row in rows.items():
    assert all(rows[n][m]==v for n,v in row.items())
xor={g:[from_gray[x^g] for x in to_gray] for g in range(16)}
generators=[xor[1<<b] for b in range(4)]
for b in range(3):
    g=lambda x: x if ((x>>b)&1)==((x>>(b+1))&1) else x^(3<<b)
    generators.append([from_gray[g(x)] for x in to_gray])
# Full physical signed graph covariance for generators of XOR ⋊ S4.
checks=0
for p in generators:
    ap={m:apply(m,p) for m in masks}
    for m,row in rows.items():
        mm,s=ap[m]
        assert {ap[n][0]:v*s*ap[n][1] for n,v in row.items()}==dict(rows[mm]);checks+=len(row)
# All odd orbits free, orientation exact, one basis vector per char.
reps=[]; orient={}
for m in masks:
    if m in orient:continue
    assert len({apply(m,p)[0] for p in xor.values()})==16
    i=len(reps); reps.append(m)
    for g,p in xor.items():
        n,s=apply(m,p)
        assert n not in orient
        orient[n]=(i,g,s)
assert len(reps)==715 and len(orient)==11440
char={}
for weight in range(5):
    ch=(1<<weight)-1
    out=[]
    for m in reps:
        row=Counter()
        for n,v in rows[m].items():
            j,g,s=orient[n]
            row[j]+=v*s*(-1)**((g&ch).bit_count())
        out.append(row)
    # G=16I. A=4W+9G, W=GH.
    assert all(out[j][i]==v for i,r in enumerate(out) for j,v in r.items())
    Amax=0; Annz=0
    for i,r in enumerate(out):
        A=dict(r)
        A={j:64*v+(144 if i==j else 0) for j,v in A.items()}
        assert i in A
        Amax=max(Amax,*map(abs,A.values())); Annz+=sum(v!=0 for v in A.values())
    # Literal full physical action on each row by orbit coefficient covariance.
    # At m in i orbit, expected coefficient action equals orientation(m) * reduced rep row.
    for m in masks:
        i,g,s=orient[m]; fac=s*(-1)**((g&ch).bit_count())
        row=Counter()
        for n,v in rows[m].items():
            j,h,t=orient[n]
            row[j]+=v*t*(-1)**((h&ch).bit_count())
        assert {j:v for j,v in row.items() if v}=={j:fac*v for j,v in out[i].items() if v}
    char[weight]={'dim':len(out),'Amax':Amax,'A_nonzero':Annz}
u4=Fraction('-6.024374478503');u8=Fraction('-1.057894059911090')
chord=(u4+3*u8)/4; excess=Fraction(-9,4)-chord
assert excess>Fraction('.0495')
print(json.dumps({'source_git':hashlib.sha1(f'blob {len(src)}\0'.encode()+src).hexdigest(),'edges':len(edges),'masks':len(masks),'hops':hops,'occupied_bonds':dcount,'group_generator_checks':checks,'orbits':len(reps),'all_char_dim':len(reps),'chars':char,'U_chord':str(chord),'strict_excess':str(excess),'candidate_solved':False},indent=2))
