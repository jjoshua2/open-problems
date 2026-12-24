"""prep.py PR...: export code + weights of the entries, check sha256."""
import json,re,subprocess,sys,os,hashlib
R='/home/claude/open-problems'
rows=json.load(open('rows.json'))
def sh(*a,**k): return subprocess.run(a,capture_output=True,cwd=R,**k)
def parse(u):
    m=re.search(r'github.com/([\w-]+)/([\w.-]+)/(?:tree|raw|blob)/([^/]+)/?(.*)$',u); return m.groups()
for d in rows:
    if d['instance'][:3]!='HEG' or 'qmbl-artifacts' in d['code_url'] or d['pr'] in (46,): 
        if d['pr']!=46: continue
    if sys.argv[1:] and str(d['pr']) not in sys.argv[1:]: continue
    o,rep,ref,path=parse(d['code_url'])
    assert (o,rep)==('jjoshua2','open-problems'),d['code_url']
    o2,rep2,ref2,p2=parse(d['checkpoint_url']); assert (o2,rep2)==('jjoshua2','open-problems')
    ep,fn=d['entry_point'].split(':')
    f=os.path.join(path,ep)
    shas=[]
    for r in (ref,ref2):
        if sh('git','cat-file','-e',r+'^{commit}').returncode:
            x=sh('git','fetch','--depth','1','origin',r); assert x.returncode==0,(d['pr'],x.stderr)
            shas.append(sh('git','rev-parse','FETCH_HEAD').stdout.decode().strip())
        else: shas.append(r)
    out=f"code/{d['pr']}"; os.makedirs(out,exist_ok=True)
    # the folder that holds the entry file
    if sh('git','cat-file','-e',f'{shas[0]}:{f}').returncode: f=ep
    top=os.path.dirname(f)
    a=sh('git','archive',shas[0],top); assert a.returncode==0,(d['pr'],a.stderr)
    subprocess.run(['tar','x','-C',out],input=a.stdout,check=True)
    w=sh('git','show',f'{shas[1]}:{p2}').stdout
    h=hashlib.sha256(w).hexdigest()
    ext=os.path.splitext(p2)[1]; open(f'{out}/ck{ext}','wb').write(w)
    ok=h==d['checkpoint_sha256']
    cfg=[x for x in subprocess.run(['find',out,'-name','*config*.npz'],capture_output=True,text=True).stdout.split()]
    ins=d['instance'].split('/')[1]
    cfg=[c for c in cfg if ins in c or 'states/' not in c]
    info=dict(pr=d['pr'],instance=d['instance'],E=float(d['energy_per_site']),s=float(d['sigma_per_site']),file=f'{out}/{f}',fn=fn,params=f'{out}/ck{ext}',commit=shas[0],ck_commit=shas[1],sha=h,sha_ok=ok,configs=cfg)
    json.dump(info,open(f'{out}/info.json','w'),indent=1)
    print(d['pr'],d['instance'],ok,shas[0][:8],os.path.exists(info['file']),cfg)
