from loop import *; import su2
PW={}
for q in (((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))):
    (a_,b_),(c_,d_)=q; comp=[('z','z',1.),('+','-',.5),('-','+',.5)]; t=[]
    for u in comp:
        for v in comp:
            w_=[None]*4; w_[a_],w_[b_],w_[c_],w_[d_]=u[0],u[1],v[0],v[1]; f=[o for o in w_ if o!='z']
            if f and f[0]=='-': continue
            t.append((tuple(w_),u[2]*v[2]))
    PW[tuple(t)]=q
def terms(F):
    out={}
    for (pos,ws),c in F.items():
        k=(pos,((0,1),)) if len(pos)==2 else (pos,PW[ws]); out[k]=out.get(k,0)+c
    return out
def seed_dims(n,half,m=2):
    """half=1: half-integer spins on the cut that closes a period"""
    return [{1:m,3:1} if (y+1+half)%2 else {0:m,2:m} for y in range(n)]
def grow(S,m,cycles=1,sweeps=3):
    while max(sum(d.values()) for d in S.D)<m:
        b=sum(sum(d.values()) for d in S.D); S.expand(min(m,2*max(sum(d.values()) for d in S.D))); S.sweep();S.sweep()
        if sum(sum(d.values()) for d in S.D)<=b: break
    for _ in range(cycles):
        S.truncate(int(m*.75)); S.expand(m); [S.sweep() for _ in range(sweeps)]
def widen(F,H0,H):
    """couplings of an H0-cell strip placed on an H-cell strip: terms near the lower edge stay, terms near the upper edge move up"""
    if H==H0: return F
    old=Kagome(H0); lat=Kagome(H); N=strip_model(lat); n=lat.n
    for (pos,ws),v in F.items():
        s=[old.site(0,p) for p in pos]
        if all(y<=1 and not (l==2 and y==1) for _,y,l in s): u=s
        elif not any(y<H0-3 or (y==H0-3 and l<2) for _,y,l in s): u=[(x,y+H-H0,l) for x,y,l in s]
        else: continue
        q=[lat.where(z) for z in u]
        if any(k for k,_ in q): continue
        p=[z[1] for z in q]; m=min(p)//n*n
        if p!=sorted(p): continue
        N[(tuple(z-m for z in p),ws)]=v
    return N
