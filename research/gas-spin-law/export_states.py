import re,subprocess,os,json
R='/home/user/open-problems';O='/home/user/states'
t=open('/tmp/meta.txt').read().split('### ')[1:]
out=[]
def git(*a): return subprocess.run(['git','-C',R,*a],capture_output=True)
for b in t:
    h=b.split('\n')[0].split(); br,f=h
    m=re.search(r'code_url: "?([^"\s]+)',b); c=re.search(r'checkpoint_url: "?([^"\s]+)',b)
    ep=re.search(r'entry_point: "?([^"\s]+)',b)
    if not m: out.append((br,f,None)); continue
    cu=m.group(1); ck=c.group(1) if c else ''
    mm=re.search(r'jjoshua2/([^/]+)/(?:tree|blob)/(.+)',cu)
    if not mm or mm.group(1)!='open-problems': out.append((br,f,cu)); continue
    rest=mm.group(2)
    # ref resolution
    ref=None
    parts=rest.split('/')
    for k in range(1,len(parts)+1):
        r='/'.join(parts[:k])
        for cand in (r,'origin/'+r):
            if git('rev-parse','-q','--verify',cand+'^{commit}').returncode==0: ref=cand;path='/'.join(parts[k:]);break
        if ref: break
    if not ref: out.append((br,f,'NOREF '+cu)); continue
    epf=ep.group(1).split(':')[0]
    d=os.path.join(path,os.path.dirname(epf)).strip('/')
    name=f.split('/')[2]+'__'+f.split('/')[3]
    dst=f'{O}/{name}'; os.makedirs(dst,exist_ok=True)
    p=subprocess.run(f"git -C {R} archive {ref} '{d}' | tar x -C {dst} --strip-components={len(d.split('/'))}",shell=True,capture_output=True)
    cm=re.search(r'raw/(.+)|/blob/(.+)',ck)
    out.append((br,name,epf,d,os.path.basename(ck),git('rev-parse',ref).stdout.decode()[:10],p.stderr.decode()[:100],sorted(os.listdir(dst))[:12]))
json.dump(out,open(O+'/index.json','w'),indent=0)
for o in out: print(*o[1:],sep=' | ')
