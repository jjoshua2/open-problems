import sys,json,hashlib,base64,copy,types,unittest,resource,signal,os
from fractions import Fraction
data=json.load(sys.stdin); code,test=data["s"],data["t"]
assert hashlib.sha256(code.encode()).hexdigest()=="0cd7b17340d2c6a586a07630eb691cb321152a6df8348858925eb3be17970663"
assert hashlib.sha256(test.encode()).hexdigest()=="18c55df7bc78ac0a30708e6bc1b11d1e11d1d23d9710901b6d986397a9025f04"
os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
for k,v in ((resource.RLIMIT_CPU,10),(resource.RLIMIT_AS,128<<20),(resource.RLIMIT_CORE,0),(resource.RLIMIT_FSIZE,0)):resource.setrlimit(k,(v,v))
signal.alarm(10)
mod=types.ModuleType("hchain39_rational_codec");sys.modules[mod.__name__]=mod
exec(compile(code,"hchain39_rational_codec.py","exec"),mod.__dict__)
tests=types.ModuleType("synthetic_codec_tests");sys.modules[tests.__name__]=tests
exec(compile(test,"synthetic_codec_tests.py","exec"),tests.__dict__)
res=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromModule(tests))
assert res.wasSuccessful()
# Independently transcribed wire layout, no science formulas nor reader/encoder internals used.
q=[("i",1),("a",(9,8)),("c",(9,8)),("exp_majorant",(24,27)),("m",2),("pow2_lower",(1,33)),("sqrt_arg",(8,9)),("sqrt_floor_tick",12),("f",(20,49)),("weighted",(37,64))]
k=[("i",1),("j",1),("overlap4",(51,51)),("root4_ceil_tick",9),("mu",(17,16)),("weighted",(42,40))]
nuc=[("separation",1),("count",1),("distance",(10,8)),("term",(9,10))]
agg=[("q_0",(78,64)),("tau",(213,210)),("K_hi",(277,287)),("hardy.sqrt_arg",(278,287)),("hardy.sqrt_ceil_tick",43),("hardy.per_atom_ee_upper",(43,9)),("V_nn",(55,46)),("pre_ceiling",(409,341)),("physical_tick",(72,4))]
canon=lambda x:(json.dumps(x,sort_keys=True,separators=(",",":"),ensure_ascii=True,allow_nan=False)+"\n").encode("ascii")
sha=lambda b:hashlib.sha256(b).hexdigest()
def get(d,k):
    z=k.split(".")
    return d[z[0]][z[1]] if len(z)==2 else d[k]
def put(d,k,x):
    z=k.split(".")
    if len(z)==2:d[z[0]][z[1]]=x
    else:d[k]=x
def integer(x,w):return x.to_bytes(w,"big")
def raw_value(x,w):
    if type(w)is int:return integer(x,w)
    f=Fraction(x)
    return integer(f.numerator,w[0])+integer(f.denominator,w[1])
def manual(raw,wire):
    expected=json.loads(raw); encoded=json.loads(wire)
    p=len(expected["proof"]["a"]);N=expected["N"];p0=expected["proof"]
    size=16+321*p+228*p*p+39*(N-1)+2716
    head=b"H39RAT1\0"+bytes((p,N,p,p*p,N-1))+integer(size,2)+b"\0"
    parts=[head]
    for key,layout in (("q_terms",q),("kinetic_terms",k),("nuclear_terms",nuc)):
        for row in p0[key]:
            parts.extend(raw_value(row[name],width)for name,width in layout)
    parts.extend(raw_value(get(p0,key),width)for key,width in agg)
    payload=b"".join(parts); assert len(payload)==size
    proof=encoded["proof"]; meta=proof.pop("codec")
    assert meta["version"]=="B-FIXED-RATIONAL-1" and meta["payload"]==base64.b64encode(payload).decode("ascii")
    assert meta["payload_sha"]==sha(payload) and meta["legacy_sha"]==sha(raw) and meta["legacy_bytes"]==len(raw)
    # Separate manually indexed decoder reconstructs *every* legacy scalar/record.
    b=base64.b64decode(meta["payload"],validate=True);assert b[:16]==head;pos=16
    def readint(w):
        nonlocal pos
        z=int.from_bytes(b[pos:pos+w],"big");pos+=w;return z
    def readval(w):
        if type(w)is int:return readint(w)
        return str(Fraction(readint(w[0]),readint(w[1])))
    for key,layout,count in (("q_terms",q,p),("kinetic_terms",k,p*p),("nuclear_terms",nuc,N-1)):
        proof[key]=[{name:readval(width)for name,width in layout}for _ in range(count)]
    for key,width in agg:put(proof,key,readval(width))
    assert pos==len(b) and canon(encoded)==raw and len(wire)<=23800 and len(raw)<=131072
# 48 count combinations, authored fabricated small values only.
count=0
for p in (3,6):
    for N in range(4,51,2):
        x=tests.fabricated(p,N,False);raw=canon(x);wire=mod.encode(raw);manual(raw,wire);assert mod.decode(wire)==raw;count+=1
# Largest-width fabricated inputs, both selector variants and identical independent wire payload.
maxima=[]
for signed in (False,True):
    x=tests.fabricated(6,50,True)
    if signed: x=tests.actual_role_shape(x)
    raw=canon(x);wire=mod.encode(raw);manual(raw,wire);assert mod.decode(wire)==raw and mod.encode(mod.decode(wire))==wire;maxima.append((len(raw),len(wire),sha(raw),sha(wire)))
print("INDEPENDENT MANUAL WIRE PASS",count,"small shape combinations",maxima,flush=True)
signal.alarm(0)
