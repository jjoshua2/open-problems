from projection import *

"""Independent fixed fixtures and newly generated rational actual-lattice trial."""
import json,hashlib,sys,math
from fractions import Fraction as Q
from itertools import product
from collections import Counter,defaultdict
def checked_fixture(fixtures):
    for k,x in fixtures.items():
        b=x["text"].encode();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==x["git"],k
    return {k:json.loads(x["text"]) if k!="pyro_reversal_nonwin" else x["text"] for k,x in fixtures.items()}
def rejected(fn):
    try:fn()
    except ValueError:return
    raise AssertionError("invalid input accepted")
def toy():
    # Predetermined rational rotated basis eigenstates; real orthogonal O not a site permutation.
    O=((Q(3,5),Q(-4,5),0,0),(Q(4,5),Q(3,5),0,0),(0,0,Q(5,13),Q(-12,13)),(0,0,Q(12,13),Q(5,13)))
    assert mm(O,transpose(O))==identity(4)
    conj=lambda d:mm(mm(O,tuple(tuple(Q(d[i])if i==j else Q(0)for j in range(4))for i in range(4))),transpose(O))
    H=conj([-3,2,5,-1]);R=conj([1,1,-1,-1]);S=conj([1,-1,1,-1]);P=conj([1,1,1,0]);v=mv(O,(Q(2),Q(1),Q(3),Q(0)))
    ns,hs,a=certify_dense(H,[R,S],v,P)
    assert [x["energy"]for x in a["branches"]]==[-3,5,2,None]
    assert [x["probability"]for x in a["branches"]]==[Q(4,14),Q(9,14),Q(1,14),0]
    assert a["best"]==0 and extend_character(ns,hs,0)["branches"][0]["energy"]==-3
    _,_,b=certify_dense(H,[R,R],v,P)
    assert b["branches"][1]["norm"]==b["branches"][2]["norm"]==0
    # Nearly-null odd projected state: raw covariance avoids subtracting divided energies.
    n=2**100+1;h=-2*2**100+3;r=2**100-1;s=-2*2**100-3
    e=extend_one(n,h,r,s)
    assert e["branches"][0]["energy"]==-2 and e["branches"][1]["energy"]==3 and e["covariance_num"]<0
    uncertain=interval_screen([n-2,n+2],[h-2,h+2],[r-2,r+2],[s-2,s+2])
    assert uncertain["minus_norm"][0]<=0 and uncertain["minus_verdict"]=="inconclusive"
    # All three exact quantities are essential: positivity, covariance sign, commuting model.
    exact=interval_screen([n,n],[h,h],[r,r],[s,s]);assert exact["plus_improves"] and exact["minus_verdict"]=="no_improvement"
    # A float cannot be silently interpreted as a rational certificate.
    X=((0,1),(1,0));Z=((1,0),(0,-1));I=identity(2)
    checks=[lambda:checked_operators(((0,1),(0,0)),[X]),
        lambda:checked_operators(I,[((1,1),(0,-1))]),
        lambda:checked_operators(I,[((2,0),(0,2))]),
        lambda:checked_operators(I,[X,Z]),
        lambda:checked_operators(Z,[X]),
        lambda:checked_operators(I,[X],((1,0),(0,0))),
        lambda:checked_operators(I,[],((2,0),(0,0))),
        lambda:certify_dense(I,[Z],(0,1),((1,0),(0,0))),
        lambda:certify_dense(I,[Z],(0,0)),
        lambda:summarize_overlaps([1,2],[0,0]),
        lambda:summarize_overlaps([1,1],[0,1]),
        lambda:summarize_overlaps([1.0,0],[0,0]),
        lambda:geometry_involutions([0,1,2],[(0,1,1),(1,2,2)],[{0:2,1:1,2:0}]),
        lambda:geometry_involutions([0,1],[(0,1,1)],[{0:1,1:0}],{0:0,1:1}),
        lambda:geometry_involutions([0,1,2],[(0,1,1)],[{0:1,1:2,2:0}]),
        lambda:interval_screen([0,1],[0,0],[0,0],[0,0]),
        lambda:extend_one(1,0,0.0,0),
        lambda:extend_character([1,1,0,0],[0,0,0,0],1)]
    for fn in checks:rejected(fn)
    print("held-out rational rotated operators, zero/redundant and near-null norm, negative controls",len(checks),"PASS")
def historical(j):
    for prefix,R,RF,scale,upkey in [("sh",("norm_rot","H_rot"),("norm_rotflip","H_rotflip"),20*144,"physical_upper"),("cb",("norm_R","H_R"),("norm_RF","H_RF"),240,"upper")]:
        a=j[prefix+"_old"];b=j[prefix+"_new"]
        ns=[int(a["norm_self"]),int(a["norm_cross"]),int(b[R[0]]),int(b[RF[0]])]
        hs=[int(a["H_self"]),int(a["H_cross"]),int(b[R[1]]),int(b[RF[1]])]
        # F is low-bit existing + character; add spatial R, not claimed as arbitrary global parity optimizer.
        e=extend_character(ns,hs,0,scale);p,m=e["branches"]
        assert e["covariance_num"]<0 and p["energy"]<e["baseline"]<m["energy"]
        full=summarize_overlaps(ns,hs,scale)
        assert full["branches"][0]["energy"]==p["energy"] and full["branches"][2]["energy"]==m["energy"]
        if prefix=="sh":
            assert int(b["norm_projected"])==4*full["branches"][0]["norm"] and int(b["H_projected"])==4*full["branches"][0]["numerator"]
            assert p["energy"]==Q(b["exact_energy"]) and m["energy"]==Q(int(j["sh_odd"]["H"]),scale*int(j["sh_odd"]["norm"]))
        else:
            assert int(b["norm_sum"])==4*full["branches"][0]["norm"] and int(b["num_sum"])==4*full["branches"][0]["numerator"]
            assert p["energy"]==Q(b["rayleigh"]) and int(b["odd_norm"])==4*full["branches"][2]["norm"] and m["energy"]==Q(b["odd_E"])
        upper=Q(math.ceil(p["energy"]*10**9),10**9);assert upper==Q(b[upkey])
        print(prefix,"certified baseline",float(e["baseline"]),"even",float(p["energy"]),"odd",float(m["energy"]),"odd probability",float(e["minus_norm_ratio"]),"normalized covariance",float(e["covariance"]),"outward",upper)
    # Actual prior pyrochlore block multiplicity graph; no need full site map if coarse necessary condition fails.
    g=j["pyro_graph"];N=len(g["coords"]);E=Counter(tuple(sorted(x[:2]))for x in g["links"])
    P={i:N-1-i for i in range(N)};R=Counter({tuple(sorted((P[a],P[b]))):m for (a,b),m in E.items()})
    assert N==24 and sum(E.values())==68 and sum((E-R).values())==40 and sum((R-E).values())==40
    assert sum(m for p,m in E.items()if 0 in p)==2 and sum(m for p,m in E.items()if N-1 in p)==4
    rejected(lambda:geometry_involutions(range(N),[(i,k,1)for i,k,*_ in g["links"]],[P]))
    print("pyrochlore path reversal rejected",sum((E-R).values()),"of",sum(E.values()),"link multiplicities; endpoint degrees 2,4")
    coords=list(product(range(3),repeat=2));I={x:i for i,x in enumerate(coords)}
    dims=[32,40,40,40,40,40,40,32]
    turn=[I[2-y,x]for x,y in coords]
    assert any(turn[turn[i]]!=i for i in range(9))
    plan=dense_overlap_peak(dims,turn);rev=dense_overlap_peak(dims,list(reversed(range(9))))
    assert plan==dict(peak_entries=2621440000,min_scalar_products=10915676211200)
    print("Shastry C4 dense overlap RESOURCE ONLY",plan,"bytes",8*plan["peak_entries"],"reversal",rev)
def fresh_actual(j):
    meta=j["small_official"];assert meta["instance_id"]=="J1J2/square_16_P_0.5" and meta["n_sites"]==16 and meta["boundary"]=="P" and meta["params"]["J2"]==.5
    # The .5 from official JSON is exactly rational 1/2 and not an input to arithmetic.
    L=4;N=16;weights={}
    for x,y in product(range(L),repeat=2):
        a=x+L*y
        for dx,dy,w in ((1,0,2),(0,1,2),(1,1,1),(1,-1,1)):
            b=(x+dx)%L+L*((y+dy)%L);e=tuple(sorted((a,b)));assert e not in weights;weights[e]=w
    assert Counter(weights.values())=={2:32,1:32}
    # Independently check unordered-pair periodic geometry explicitly both shells.
    E2={}
    for a,b in combinations(range(N),2):
        dx=(a%4-b%4+2)%4-2;dy=(a//4-b//4+2)%4-2
        w=2 if abs(dx)+abs(dy)==1 else 1 if abs(dx)==abs(dy)==1 else 0
        if w:E2[a,b]=w
    assert E2==weights
    def H(v):
        z=defaultdict(int)
        for s,c in v.items():
            for (a,b),w in weights.items():
                d=((s>>a)^(s>>b))&1;z[s]+=w*(1-2*d)*c
                if d:z[s^((1<<a)|(1<<b))]+=2*w*c
        return {s:x for s,x in z.items()if x}
    def inner(a,b):return sum(x*b.get(k,0)for k,x in a.items())
    def permute(v,p):return {sum(((s>>i)&1)<<p[i]for i in range(N)):x for s,x in v.items()}
    # diagonal reflection and half turn, commuting and preserving fixed Mz.
    P=[{i:(i//4)+4*(i%4) for i in range(N)},{i:((-i%4)%4)+4*((-(i//4))%4)for i in range(N)}]
    assert geometry_involutions(range(N),[(a,b,w)for (a,b),w in weights.items()],P)
    v={0:1}
    for y in range(L):
        for x in (0,2):
            a=x+L*y;b=a+1;v={s|(1<<k):x*sg for s,x in v.items()for k,sg in ((a,1),(b,-1))}
    # Fixed dimer seed and four predeclared H-polynomial doses; no tuning.
    for k in range(4):
        hv=H(v);assert all(s.bit_count()==8 for s in v) and all(s.bit_count()==8 for s in hv)
        o=[v]
        for p in P:o += [permute(a,p)for a in o]
        ns=[inner(v,a)for a in o];hs=[inner(hv,a)for a in o]
        ans=summarize_overlaps(ns,hs,8*N)
        for c,b in enumerate(ans["branches"]):
            proj=defaultdict(int)
            for m,w in enumerate(o):
                sg=(-1)**((m&c).bit_count())
                for s,x in w.items():proj[s]+=sg*x
            proj={s:x for s,x in proj.items()if x}
            assert all(s.bit_count()==8 for s in proj);assert inner(proj,proj)==16*b["norm"]
            assert inner(proj,H(proj))==16*b["numerator"]
            for i,p in enumerate(P):assert permute(proj,p)=={s:((-1 if c&(1<<i) else 1)*x)for s,x in proj.items()}
        if k==2:assert ans["branches"][0]["energy"]==Q(-40765809,85781200)
        print("actual16P J1J2 .5",k,"baseline",str(ans["baseline"]),"characters",[str(x["energy"])for x in ans["branches"]],"best",ans["best"])
        v={s:128*v.get(s,0)-hv.get(s,0)for s in set(v)|set(hv)};v={s:x for s,x in v.items()if x}
    print("Actual16P exact ED nominal was stronger; method demonstration only, not record.")
def run(fixtures):
    j=checked_fixture(fixtures);toy();historical(j);fresh_actual(j)
    print("ALL PROJECTION REFRACTOR TESTS PASS")

if __name__=='__main__':
    with open(sys.argv[1] if len(sys.argv)>1 else 'fixtures.json') as f:run(json.load(f))
