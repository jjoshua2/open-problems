# Portable copy: only source directory and replay deadline parameterized. Original frozen source SHA256 e45a3bc8289d2d7d1e84e42dd59ba6b022a18406013d73bf33e033881ac56ae6.
import sys, os, json, hashlib, resource, datetime, time
from fractions import Fraction as F
from pathlib import Path
LIMIT=134217728
DEADLINE=time.time()+300  # standalone reproducibility allowance; original absolute deadline 2027-01-01T03:22:48Z
ROOT=Path(os.environ.get("N3_PINNED_SOURCES", "sources"))
SOURCE="168bd1f8022dfc3d24c6d3b4f17c855a33a78eac"
RAW="62ea439f9bf841162a1b34af64190448fd02da24"
PINS=[SOURCE,RAW,"600a179b87f005fefc9199ffbec52be03940a6fb","293842403790f68adb93f2d96ce185686928f2ea","1d6dad7db456f1727ad3aa2a00dbb9713e15487a","77337817fcfbe55990038319426d8e7dac135f00","10f4071332c15eb22e136d692f292285ef99c9ed","df6182fa509f17587028259656d5d0e47086ec33","850151991617cb47768fe40e41d6ce43c9716f2c","724a5092f91e776157cfa21e8e667917e6fa23ea"]
def guard():
    assert time.time()<DEADLINE
    assert len(os.sched_getaffinity(0))==1
    assert resource.getrlimit(resource.RLIMIT_AS)==(LIMIT,LIMIT)
    assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024<LIMIT
def gitblob(b): return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def pin(b,expected):
    if gitblob(b)!=expected: raise ValueError("source hash")
    return b
def source_pins():
    out={}
    for h in PINS:
        guard()
        b=pin((ROOT/h).read_bytes(),h)
        out[h]=hashlib.sha256(b).hexdigest()
    return out
def quotient(n,h,w):
    if not (0<n[0]<=n[1] and 0<h[0]<=h[1] and w>0):
        raise ValueError("bad positive intervals")
    return (w*(1+F(h[0],n[1])),w*(1+F(h[1],n[0])))
def tick(x,up=False):
    z=x*10**15
    return -((-z.numerator)//z.denominator) if up else z.numerator//z.denominator
def dec(k):
    sign="-" if k<0 else ""
    k=abs(k)
    return sign+str(k//10**15)+"."+str(k%10**15).zfill(15)
def fs(x): return str(x.numerator)+"/"+str(x.denominator)
def extraction(trial_hi,doublet_floor,scope):
    if scope!="full_Shalf_L0odd_COM0_Kge4" or doublet_floor<=trial_hi:
        raise ValueError("not a certified quartet extraction")
    return trial_hi
def branch(E,S,h):
    assert S in (F(1,2),F(3,2))
    return min(E-h*m for m in ([F(-1,2),F(1,2)] if S==F(1,2) else [F(-3,2),F(-1,2),F(1,2),F(3,2)]))
def crossing(l0,u0,lq,uq,old,small,big,reserve):
    if not l0<=u0<lq<=uq<=old: raise ValueError("missing strict ordered floors")
    lo,hi=lq-u0,uq-l0
    r_small=branch(lq,F(3,2),small)-branch(u0,F(1,2),small)
    r_big=branch(l0,F(1,2),big)-branch(uq,F(3,2),big)
    assert (r_small,r_big)==(lo-small,big-hi)
    assert branch(lq,F(3,2),small)==branch(lq,F(3,2),-small)
    assert branch(u0,F(1,2),small)==branch(u0,F(1,2),-small)
    assert branch(l0,F(1,2),big)==branch(l0,F(1,2),-big)
    assert branch(uq,F(3,2),big)==branch(uq,F(3,2),-big)
    return lo,hi,r_small,r_big,old-uq,(old-l0)-lo,(uq-l0)-lo,r_small>=reserve,r_big>=reserve
def reject(fn):
    try: fn()
    except (ValueError,AssertionError): return True
    return False
def generic():
    assert quotient((2,3),(5,7),F(1,4))==(F(2,3),F(9,8))
    assert quotient((5,7),(2,3),F(1,4))!=(F(2,3),F(9,8))
    assert reject(lambda:quotient((0,3),(5,7),F(1,4)))
    assert reject(lambda:quotient((3,2),(5,7),F(1,4)))
    assert reject(lambda:pin(b"bad",SOURCE))
    assert reject(lambda:extraction(F(3),F(4),"finite_Ritz"))
    assert reject(lambda:extraction(F(3),F(3),"full_Shalf_L0odd_COM0_Kge4"))
    assert extraction(F(3),F(4),"full_Shalf_L0odd_COM0_Kge4")==3
    q=crossing(F(1),F(6,5),F(2),F(11,5),F(5,2),F(1,2),F(3,2),F(1,10))
    assert q[:4]==(F(4,5),F(6,5),F(3,10),F(3,10)) and q[-2:]==(True,True)
    assert reject(lambda:crossing(F(1),F(2),F(2),F(3),F(4),F(1,2),F(4),F(1,10)))
    for h in (F(1),F(-1)):
        assert branch(F(1),F(1,2),h)==F(1,2)
        assert branch(F(2),F(3,2),h)==F(1,2)
        assert F(2)-h*F(1,2)!=branch(F(2),F(3,2),h) or h<0
        assert F(2)-h*F(3,4)!=branch(F(2),F(3,2),h)
    assert tick(F(1,3))==333333333333333 and tick(F(1,3),True)==333333333333334
    assert tick(F(-1,3))==-333333333333334 and tick(F(-1,3),True)==-333333333333333
    # Three-electron spin projections: each of two doublet orbital copies
    # and one quartet orbital copy; count all winners, not magnetic energies.
    states=[(F(1),m) for _ in range(2) for m in [F(-1,2),F(1,2)]]+[(F(2),m) for m in [F(-3,2),F(-1,2),F(1,2),F(3,2)]]
    def winners(h):
        e=[x-h*m for x,m in states]; return e.count(min(e))
    assert [winners(h) for h in [F(0),F(1,2),F(-1,2),F(1),F(-1),F(2),F(-2)]]==[4,2,2,3,3,1,1]
    # Mixed-vector toy: trial E=3 consists of doublet E4, quartet E2,
    # each with half norm. Pure-quartet inference would misstate E.
    assert (F(4)+F(2))/2==3 and F(2)<3
    return ["directed_ratio_order","swap","zero/reversed_N","source_mutation","finite_lower_reject","strict_mixed_extraction","mixed_not_pure","strict_positive_crossing","fixed_M_wrong","half_coupling_wrong","sign_symmetry","signed_ticks","multiplicity"]
def actual():
    pins=source_pins()
    s=json.loads(pin((ROOT/SOURCE).read_bytes(),SOURCE),parse_float=F)
    assert s["model"]=="QDot2D" and s["lattice"]=="harmonic" and s["boundary"]=="O" and s["n_sites"]==3 and s["params"]=={"omega":F(7,25),"N_up":2,"N_dn":1}
    p=json.loads(pin((ROOT/RAW).read_bytes(),RAW))
    assert (p["n"],p["count"],p["primitive"])==(74,2775,8310)
    assert int(p["scale"])>0 and p["gram"]["pass"] is True
    n=tuple(map(int,p["N"])); h=tuple(map(int,p["H"]))
    a,b=quotient(n,h,F(7,25))
    tq=(tick(a),tick(b,True))
    assert tq==tuple(map(int,p["ticks"]))
    l0,u0,lq,old,m4,pole=map(F,["2.1496106","2.232169955439544","2.276392075773553","2.394787256593482","2.397582417097251","2.579563529780002"])
    assert old<min(m4,pole)
    uq=extraction(F(tq[1],10**15),m4,"full_Shalf_L0odd_COM0_Kge4")
    lo,hi,small,big,imp,oldwidth,newwidth,gsmall,gbig=crossing(l0,u0,lq,uq,old,F(".040"),F(".150"),F(".001"))
    primary=imp>=F(".100")
    vals={"quartet_U":uq,"doublet_floor_margin":m4-uq,"crossing_lo":lo,"crossing_hi":hi,"small_reserve":small,"large_reserve":big,"quartet_improvement":imp,"old_width":oldwidth,"new_width":newwidth,"width_improvement":oldwidth-newwidth}
    assert all((v*10**15).denominator==1 for v in vals.values())
    return {"pins":pins,"raw_N":list(map(str,n)),"raw_H":list(map(str,h)),"scale":p["scale"],"quotient_exact":[fs(a),fs(b)],"quotient_ticks":list(map(dec,tq)),"physical_Hstar":{k:dec(tick(v)) for k,v in vals.items()},"gate_primary":primary,"gate_small":gsmall,"gate_big":gbig,"all_pass":primary and gsmall and gbig,"multiplicities":{"zero":4,"between":2,"crossing":3,"above":1},"scope":"auxiliary spin-only; zero-field first spin unresolved"}
guard()
mode=sys.argv[1]
started=time.monotonic()
if mode=="generic": result={"controls":generic(),"target_evaluated":False,"pins":source_pins()}
elif mode=="actual":
    assert sys.argv[2]=="ROOT-AUTHORIZED-FROZEN-PRELOCK"
    result=actual()
else: raise ValueError("mode")
guard()
result.update(affinity=sorted(os.sched_getaffinity(0)),AS=resource.getrlimit(resource.RLIMIT_AS),RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,elapsed_seconds=time.monotonic()-started)
print(json.dumps(result,sort_keys=True))
