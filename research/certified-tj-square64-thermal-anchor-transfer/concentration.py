import json,io,contextlib,base64,zlib,hashlib,sys
from fractions import Fraction as F
source=open(sys.argv[1]).read()
W=json.load(open(sys.argv[2]))
old8="-46437144765303503770166096478749893656425875404/1200187357718503033125847703207670732349875625"
new8="-3477031002959476106479426547528924009105190978026558450712943634919773787020390107803401509444844036939363887/87433004546967873236299482964512889500272926390877788390849860185083045660380221233041817201175341050281250"
new14="-167197773272141029469525617938484396539650614877640512679037875778499554123549831517383731871251600729990231058649604865843732596992894999327971219829518798240032486084753999689507351349037989411905822018339/4482756459740465460303399561702096551189220737019532763272449059237953527369458722710974124564335241646443654755520358277746447387809975735605821350243523915584196648942364462144280063846413342897448111000"
line="U={r['h']:F(r['anchor']) for r in ROWS}"
assert source.count(line)==1
def replay(U8,U14=None,weighted=False):
 v=line+"\nU[8]=F("+repr(U8)+")"
 if U14 is not None:v+="\nU[14]=F("+repr(U14)+")"
 if weighted:v+="\nfor r,b in zip(ROWS,GB):\n assert r['h']==b['h'] and r['fams']==b['fams'] and F(r['floor'])==F(b['L']) and r['B']==b['oldB'];r['B']=F(b['newB'])"
 ns={'GB':W}
 with contextlib.redirect_stdout(io.StringIO()) as b:exec(compile(source.replace(line,v),'frozen.py','exec'),ns)
 return json.loads(ns["raw"])
old=replay(old8);new=replay(new8,new14)
assert old['global_moments']==new['global_moments'] and old['thresholds']==new['thresholds']
out=[];changed=[]
for a,b in zip(old['thermal'],new['thermal']):
 assert (a['idx'],a['h'],a['fams'],a['T'],a['p0'],a['rel_L'],a['above_uniform'])==(b['idx'],b['h'],b['fams'],b['T'],b['p0'],b['rel_L'],b['above_uniform'])
 assert F(b['upper_exact'])<=F(a['upper_exact']) and F(b['p_U'])<=F(a['p_U'])
 o,n=F(a['p_U']),F(b['p_U'])
 out.append(dict(idx=a['idx'],h=a['h'],fams=a['fams'],T=a['T'],old=str(o),new=str(n),old_rel=a['rel_U'],new_rel=b['rel_U'],old_cut=a['rank_cut_k'],new_cut=b['rank_cut_k'],strict=n<o,material=o-n>=F(1,1000),rescued=o==1 and n<1))
for a,b in zip(old['named_comparisons'],new['named_comparisons']):
 if a['status']!=b['status']:changed.append(dict(idx=a['idx'],h=a['h'],cold=a['cold'],hot=a['hot'],old=a['status'],new=b['status']))
# Match latest old absolute/relative caps, if prior files supplied (registration replay uses both).
if len(sys.argv)>=5:
 old8rows=json.load(open(sys.argv[3]))['thermal']
 old14raw=zlib.decompress(base64.b64decode(open(sys.argv[4]).read()))
 assert hashlib.sha256(old14raw).hexdigest()=="b1239fbcb953b2dc30a53068734ab1bffdbdeff296d13f8cc636a1e3a26f6a90"
 p8={(r['idx'],r['T']):r for r in old8rows}
 p14={(r['idx'],r['T']):r for r in json.loads(old14raw)['thermal']}
 for r in out:
  key=(r['idx'],r['T'])
  if r['h']==8:assert(r['old'],r['old_rel'])==(p8[key]['new_p_U'],p8[key]['new_rel_U'])
  else:assert(r['old'],r['old_rel'])==(p14[key]['p_U'],p14[key]['rel_U'])
 print("all 264 old caps match latest exact registrations")
# Weighted B is optional additional proven transfer, check exact same inherited thermal-cut function and compare.
we=replay(new8,new14,True)
for a,b,z in zip(new['thermal'],we['thermal'],out):
 assert a['idx']==b['idx'] and a['T']==b['T'] and F(b['p_U'])<=F(a['p_U'])
 z['weighted']=b['p_U'];z['weighted_rel']=b['rel_U'];z['weighted_gain']=F(b['p_U'])<F(a['p_U']);z['weighted_rescue']=F(a['p_U'])==1 and F(b['p_U'])<1
raw=json.dumps(dict(thermal=out,changed=changed),sort_keys=True,separators=(',',':')).encode()
print('SUMMARY',[(h,len([a for a in out if a['h']==h]),*[sum(a[k]for a in out if a['h']==h)for k in ['strict','material','rescued','weighted_gain','weighted_rescue']])for h in [8,14]],len(changed))
assert hashlib.sha256(raw).hexdigest()=='edb7edc61ae2b0733bde286156a38de874f05e753ccc3d883facd7fa40f29802'
print('SHA',hashlib.sha256(raw).hexdigest(),len(raw))
print('ARMOR',base64.b64encode(zlib.compress(raw,9)).decode())
