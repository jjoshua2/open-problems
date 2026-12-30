from pathlib import Path
import hashlib,json,math,time,resource
from fractions import Fraction as F
P=Path('/tmp/ap4_m20');S=10**12
def readq(M):
    q=[]
    for h in json.loads((P/f'q{M}_manifest.json').read_text()):
        raw=(P/f'q{M}'/(h['sha']+'.json')).read_bytes()
        assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==h['sha']
        z=json.loads(raw)
        assert z['M']==M and z['start']==h['start']==len(q) and len(z['q'])==h['count']
        q.extend(map(int,z['q']))
    assert all(x>0 for x in q)
    return q
E=F(-5825950135565,S)
def tail(M):
    d=F(36)
    assert 1-E >= F(9*41,2*37)
    rows=[]
    for r in range(39,M,-1):
        reserve=F(r-3)-E-F(9*(r+1),2)/d
        nxt=F(reserve.numerator*S//reserve.denominator,S)
        assert nxt>0 and F(r-3)-E-nxt >= F(9*(r+1),2)/d
        rows.append((r,nxt,d));d=nxt
    return d,rows
def run(M):
    q=readq(M)
    masks=[m for m in range(16) if m.bit_count()==2]
    pos={m:i for i,m in enumerate(masks)}
    hopp=[]
    for m in masks:
        moves=[]
        for i in range(4):
            if not(m>>i&1):continue
            for j in [(i-1)%4,(i+1)%4]:
                if m>>j&1:continue
                # CAR parity from occupied sites strictly between the two sites.
                p=sum(m>>k&1 for k in range(min(i,j)+1,max(i,j)))+int(abs(i-j)==3)
                assert p%2==0
                moves.append(pos[m^(1<<i)^(1<<j)])
        hopp.append(moves)
    assert sum(map(len,hopp))==16
    # Weighted electronic adjacency Perron bound 3: alternate masks two links each
    # actually alternating occupancy masks degree4, adjacent masks degree2.
    assert all(sum((3 if len(hopp[j])==4 else 2) for j in h)<=3*(3 if len(h)==4 else 2) for h in hopp)
    ts=[]
    for r in range(M+2):
        for a in range(r+1):
            for b in range(r-a+1):
                for c in range(r-a-b+1):ts.append((a,b,c,r-a-b-c))
    ix={t:i for i,t in enumerate(ts)}
    N=6*math.comb(M+4,4);top=6*math.comb(M+3,3)
    assert len(q)==N
    hv=[0]*N;ext=[0]*(6*len(ts)-N)
    cnt=[0,0,0]
    # scatter 2 H from physical (factorial) source amplitudes, and 2B to exterior.
    for i,x in enumerate(q):
        j,e=divmod(i,6);t=ts[j];r=sum(t);m=masks[e]
        hv[i]+=2*r*x
        for ee in hopp[e]:hv[6*j+ee]-=2*x;cnt[0]+=1
        for h in range(4):
            if not(m>>h&1):continue
            u=list(t);u[h]+=1
            a=6*ix[tuple(u)]+e
            v=-3*(t[h]+1)*x
            if r==M:ext[a-N]+=v
            else:hv[a]+=v;cnt[1]+=1
            if t[h]:
                u=list(t);u[h]-=1
                hv[6*ix[tuple(u)]+e]-=3*x;cnt[2]+=1
    assert cnt[1]==cnt[2]
    gram=[0]*N;paths=0
    # explicit annihilation of every exterior component, 2B† (2Bq).
    # count individual directed cross paths (each ordered nonzero up/down pair).
    for i,x in enumerate(ext):
        j,e=divmod(i+N,6);t=ts[j];m=masks[e]
        occupied=[h for h in range(4) if (m>>h&1) and t[h]]
        paths+=len(occupied)*(len(occupied)-1)
        for h in occupied:
            u=list(t);u[h]-=1
            a=6*ix[tuple(u)]+e
            assert N-top<=a<N
            gram[a]-=3*x
    assert all(g>=0 for g in gram)
    d,rows=tail(M);D=int(d*S)
    best=None;idx=None;norm=0;ray=0;failold=0;failtarget=0
    fac=math.factorial(M)
    for i,x in enumerate(q):
        t=ts[i//6]
        w,rem=divmod(fac,math.prod(math.factorial(a) for a in t));assert not rem
        norm+=w*x*x;ray+=w*x*hv[i]
        # row ratio (H - B†B/d)q / q, exactly.
        num=2*D*hv[i]-S*gram[i]
        den=4*D*x
        if best is None or num*best[1]<best[0]*den:best=(num,den);idx=i
        failold+=num*S<-5825950263766*den
        failtarget+=num*S<-5825950250819*den
    lower=F(*best);upper=F(ray,2*norm)
    lo=(lower*S).numerator//(lower*S).denominator
    hi=-((-upper*S).numerator//(-upper*S).denominator)
    assert lower<=E
    print(json.dumps(dict(M=M,N=N,top=top,D=D,tail=[(r,str(v),str(n)) for r,v,n in rows],minIndex=idx,minNumerator=str(best[0]),minDenominator=str(best[1]),lower=str(lower),physicalRay=str(upper),norm=str(norm),energy2=str(ray),lower12=lo,upper12=hi,width=hi-lo,failOld=failold,failTarget=failtarget,transferDirected=paths,hopEdges=cnt[0],upEdges=cnt[1],downEdges=cnt[2],extRows=len(ext))))
    return lo,hi
t=time.monotonic()
assert run(18)==(-5825950263766,-5825950150819)
assert run(20)==(-5825950246518,-5825950242134)
print('PASS resources',time.monotonic()-t,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
