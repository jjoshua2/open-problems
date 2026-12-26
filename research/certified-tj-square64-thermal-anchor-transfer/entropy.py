import sys,hashlib,json,io,contextlib,zlib,base64
from fractions import Fraction as F
source=open(sys.argv[1]).read()
baseline=json.load(open(sys.argv[2]))
new8="-3477031002959476106479426547528924009105190978026558450712943634919773787020390107803401509444844036939363887/87433004546967873236299482964512889500272926390877788390849860185083045660380221233041817201175341050281250"
new14="-167197773272141029469525617938484396539650614877640512679037875778499554123549831517383731871251600729990231058649604865843732596992894999327971219829518798240032486084753999689507351349037989411905822018339/4482756459740465460303399561702096551189220737019532763272449059237953527369458722710974124564335241646443654755520358277746447387809975735605821350243523915584196648942364462144280063846413342897448111000"
a="UF={8:U8,14:U14}"
b="best=(F(row['raw_upper']),F(0))"
assert source.count(a)==source.count(b)==1
src=source.replace(a,a+"\nOLDUF=UF.copy();UF={8:F("+repr(new8)+"),14:F("+repr(new14)+")}").replace(b,"best=(F(row['raw_upper'])+(UF[h]-OLDUF[h])/(lam*norm),F(0))")
ns={}
with contextlib.redirect_stdout(io.StringIO()):exec(compile(src,'old-entropy.py','exec'),ns)
new=json.loads(ns['raw'])
assert new['tdl']==baseline['tdl']
out=[]
for a,b in zip(baseline['finite'],new['finite']):
 assert (a['h'],a['mode'],a['T'])==(b['h'],b['mode'],b['T'])
 u,v=F(a['new']),F(b['new']);assert v<=u
 out.append(dict(h=a['h'],mode=a['mode'],T=a['T'],old=str(u),new=str(v),alpha=b['alpha'],joint_bias=b.get('joint_bias'),strict=v<u,material=u-v>=F(1,1000),rescued=u==1 and v<1))
raw=json.dumps(out,sort_keys=True,separators=(',',':')).encode()
print("SUMMARY",[(h,*[sum(a[k]for a in out if a['h']==h)for k in ['strict','material','rescued']])for h in [8,14]],'TDL exact unchanged')
assert hashlib.sha256(raw).hexdigest()=='da7399c862a031352939c67e57d0def210c5da841393a59ff6ce9b26de564803'
print("SHA",hashlib.sha256(raw).hexdigest(),len(raw))
print("ARMOR",base64.b64encode(zlib.compress(raw,9)).decode())
