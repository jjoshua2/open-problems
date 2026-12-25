import numpy as np
def cluster(name):
    if name[0]=='t': L=int(name[1:]); return [(x,y) for x in range(L) for y in range(L-x)]
    if name[0]=='h': R=int(name[1:]); return [(x,y) for x in range(-R,R+1) for y in range(-R,R+1) if abs(x+y)<=R]
    if name[0]=='r': a,b=map(int,name[1:].split('x')); return [(x,y) for x in range(a) for y in range(b)]
    if name[0]=='c': # truncated triangle: side L minus corners
        L=int(name[1:]); return [(x,y) for x in range(L) for y in range(L-x) if (x,y) not in((0,0),(L-1,0),(0,L-1))]
    if name[0]=='d':
        a,b=map(int,name[1:].split('x')); return [(x,y) for x in range(a) for y in range(b) if (x,y) not in((0,0),(a-1,b-1))]
    if name=='h12': # 12-site: triangle-centred
        return [(x,y) for x in range(5) for y in range(5) if 1<=x+y<=4 and x<=3 and y<=3 and (x+y>=1) and not(x+y==4 and (x in(0,4)))][:]
def dist(d): x,y=d; return x*x+x*y+y*y
def cls(d):
    # orbit of the vector under C6v
    o=set(); x,y=d
    for _ in range(6):
        x,y=-y,x+y; o|={(x,y),(y,x)}
    return min(o)
def syms(P):
    S={p:i for i,p in enumerate(P)}; n=len(P); out=set(); c=3*np.array(P); cen=np.array(P).sum(0)
    for ref in(0,1):
        for r in range(6):
            def g(p):
                x,y=p
                if ref: x,y=y,x
                for _ in range(r): x,y=-y,x+y
                return x,y
            G=[g(p) for p in P]; sh=(cen-np.array(G).sum(0))
            if (sh%n).any(): continue
            sh=sh//n; G=[(a+sh[0],b+sh[1]) for a,b in G]
            if all(q in S for q in G): out.add(tuple(int(S[q]) for q in G))
    return sorted(out)
