"""Chain orders for an Lx x Ly lattice. path(kind,Lx,Ly) -> list of (x,y) in chain order."""
def hil(n):
    p=[]
    for d in range(n*n):
        t=d; x=y=0; s=1
        while s<n:
            rx=1&(t//2); ry=1&(t^rx)
            if ry==0:
                if rx==1: x,y=s-1-x,s-1-y
                x,y=y,x
            x+=s*rx; y+=s*ry; t//=4; s*=2
        p.append((x,y))
    return p
def snake(Lx,Ly): return [(k//Ly,(k%Ly if (k//Ly)%2==0 else Ly-1-k%Ly)) for k in range(Lx*Ly)]
def syms(p,n):
    out=[]
    for q in (p,p[::-1]):
        for f in (lambda x,y:(x,y),lambda x,y:(n-1-x,y),lambda x,y:(x,n-1-y),lambda x,y:(n-1-x,n-1-y),lambda x,y:(y,x),lambda x,y:(n-1-y,x),lambda x,y:(y,n-1-x),lambda x,y:(n-1-y,n-1-x)):
            out.append([f(*c) for c in q])
    return out
def tile(B,b,blk):   # snake of B x B blocks of side b, each a rotated copy of blk, joined end to end
    S=syms(blk,b); seq=snake(B,B); path=[]
    def rec(i,path):
        if i==len(seq): return path
        X,Y=seq[i]
        for q in S:
            c=[(X*b+x,Y*b+y) for x,y in q]
            if path and abs(path[-1][0]-c[0][0])+abs(path[-1][1]-c[0][1])!=1: continue
            r=rec(i+1,path+c)
            if r: return r
        return None
    return rec(0,[])
def path(kind,Lx,Ly):
    if kind=='snake': return snake(Lx,Ly)
    if kind=='rows': return [((x if y%2==0 else Lx-1-x),y) for y in range(Ly) for x in range(Lx)]
    if kind=='fold':   # ring order 0,5,1,4,2,3, reversed in every other row
        f=[(k//2 if k%2==0 else Lx-1-k//2) for k in range(Lx)]; return [(x,y) for y in range(Ly) for x in (f if y%2==0 else f[::-1])]
    if kind=='hilbert':
        n=1
        while n<max(Lx,Ly): n*=2
        return [c for c in hil(n) if c[0]<Lx and c[1]<Ly]
    if kind.startswith('tile'): b=int(kind[4:]); assert Lx==Ly and Lx%b==0; return tile(Lx//b,b,hil(b) if b in(2,4,8) else snake(b,b))
if __name__=='__main__':
    import sys
    for L in (8,10,12):
        for k in ('snake','hilbert','tile2','tile4','tile3','tile5','tile6'):
            if k!='snake' and k!='hilbert' and L%int(k[4:]): continue
            p=path(k,L,L)
            if not p: print(L,k,'none'); continue
            assert len(set(p))==L*L; pos={c:i for i,c in enumerate(p)}
            cut=[0]*(L*L)
            for (x,y),i in pos.items():
                for a,b in((1,0),(0,1)):
                    j=pos.get((x+a,y+b))
                    if j is not None:
                        for c in range(min(i,j),max(i,j)): cut[c]+=1
            print(L,k,'max cut',max(cut),'mean cut %.2f'%(sum(cut)/(L*L-1)),'jumps',sum(abs(a[0]-b[0])+abs(a[1]-b[1])!=1 for a,b in zip(p,p[1:])))
