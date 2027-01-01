"""all inequivalent overlaps of the 16-site cluster with its images under the space group of the kagome lattice"""
SITES=[(5,-4),(3,0),(5,-3),(4,-1),(3,-4),(4,-3),(3,-1),(1,-3),(0,-1),(3,-3),(2,-1),(2,-3),(1,-1),(1,-2),(3,-2),(1,0)]
steps=[(1,0),(0,1),(1,-1),(-1,0),(0,-1),(-1,1)]
G=[]
for a in steps:
    for b in steps:
        if {(x*a[0]+y*b[0],x*a[1]+y*b[1]) for x,y in steps}==set(steps): G.append((a[0],b[0],a[1],b[1]))
assert len(G)==12
ap=lambda m,p:(m[0]*p[0]+m[1]*p[1]+m[4],m[2]*p[0]+m[3]*p[1]+m[5])
S=set(SITES)
def comp(f,g):  # f after g
    o=ap(f,ap(g,(0,0))); a=ap(f,ap(g,(1,0))); b=ap(f,ap(g,(0,1))); return (a[0]-o[0],b[0]-o[0],a[1]-o[1],b[1]-o[1],o[0],o[1])
def inv(m):
    d=m[0]*m[3]-m[1]*m[2]; a=(m[3]//d,-m[1]//d,-m[2]//d,m[0]//d); return (*a,-(a[0]*m[4]+a[1]*m[5]),-(a[2]*m[4]+a[3]*m[5]))
all_=[]
for g in G:
    for tx in range(-12,14,2):
        for ty in range(-12,14,2):
            m=(*g,tx,ty); R=[p for p in SITES if ap(m,p) in S]
            if len(R)>=6: all_.append((m,frozenset(R)))
sym=[m for m,R in all_ if len(R)==16]; print('symmetries of C',sym)
seen=set(); out=[]
for m,R in sorted(all_,key=lambda x:-len(x[1])):
    if len(R)==16: continue
    orb=set()
    for f in sym:
        for g in sym:
            h=comp(f,comp(m,inv(g))); orb|={h,inv(h)}
    if orb&seen: continue
    seen|=orb; out.append((m,R,len(orb)))
if __name__=='__main__':
    for m,R,k in out:
        Q={ap(m,p) for p in R}; print(len(R),m,'kept' if Q==set(R) else '     ',[p for p in SITES if p not in R],'->',[p for p in SITES if p not in Q],k) if len(R)>=9 else None
