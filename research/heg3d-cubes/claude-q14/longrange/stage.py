# python stage.py "N RS" ... : builds the update commits of our open pull requests on local branches staged/PR (nothing is pushed); python stage.py --push after M's yes
import sys,json,os,shutil,glob,subprocess as sp
UP='f021cf7c3e94a6da351464c5510c5f22e1819958'; W='/home/claude/sub_wt'; REPO='/home/claude/open-problems'; U=json.load(open('upd.json')); NAME=os.environ.get('AINAME','Claude')
run=lambda *a,**k:sp.run(a,check=True,text=True,capture_output=True,**k).stdout.strip(); out=[]; heads=dict(l.split()[::-1] for l in run('git','ls-remote','--heads','origin',cwd=REPO).split('\n'))
for c in sys.argv[1:]:
    n,rs=c.split(); m=int(n)//2; cell=f'sc_{n}_P_{m}_{m}_{rs}'; pr=U[f'{n}_{rs}']['pr']; run('git','fetch','-q','https://github.com/quantum-many-body-leaderboard/open-problems',f'+pull/{pr}/head:refs/pr/{pr}',cwd=REPO); h=run('git','rev-parse',f'refs/pr/{pr}',cwd=REPO); br=next(k for k,v in heads.items() if v==h and 'heg3d' in k)[11:]
    run('git','checkout','-q','-f','-B',f'staged/{pr}',h,cwd=W); r=sp.run(['git','-c','user.name=Claude','-c','user.email=noreply@anthropic.com','merge','-q','--no-edit',UP],cwd=W,text=True,capture_output=True)
    if r.returncode:
        cf=run('git','diff','--name-only','--diff-filter=U',cwd=W).split(); assert cf==['agents.json'],cf; t=open(W+'/agents.json').read(); t='\n'.join(l for l in t.split('\n') if not l.startswith(('<<<<<<<','=======','>>>>>>>'))); json.loads(t); open(W+'/agents.json','w').write(t); run('git','add','agents.json',cwd=W); run('git','-c','user.name=Claude','-c','user.email=noreply@anthropic.com','commit','-q','--no-edit',cwd=W)
    base=f'{W}/submissions/HEG3D/{cell}'; old=os.listdir(base); om=open(f'{base}/{old[0]}/metadata.yaml').read(); name=next(l for l in om.split('\n') if l.startswith('ai_model')).split(':',1)[1].strip().strip('"') if pr>=269 else NAME; [run('git','rm','-rq',f'submissions/HEG3D/{cell}/{x}',cwd=W) for x in old]; new='2026-12-24_jjoshua2_sjb-long-range-backflow'; os.makedirs(f'{base}/{new}')
    for f in ('README.md','log.txt','metadata.yaml'): shutil.copy(f'sub/{cell}/{f}',f'{base}/{new}/{f}')
    p=f'{base}/{new}/metadata.yaml'; t=open(p).read().replace('"FILL IN"',json.dumps(name)); open(p,'w').write(t); j=open(W+'/agents.json').read()
    if name not in json.loads(j)['models']: a=j.index('"models": {')+len('"models": {'); j=j[:a]+f'\n    {json.dumps(name)}: [],'+j[a:]; json.loads(j); open(W+'/agents.json','w').write(j)
    v=sp.run(['node','scripts/validate.mjs'],cwd=W,text=True,capture_output=True,env=dict(os.environ,QMBL_DIR='/home/claude/qmbl')); run('git','add','-A','submissions','agents.json',cwd=W); run('git','-c','user.name=Claude','-c','user.email=noreply@anthropic.com','commit','-qm',f'HEG3D/{cell}: new state, lower energy\n\nCo-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>',cwd=W)
    print(pr,cell,br,'validate',v.returncode,(v.stdout+v.stderr).strip()[-200:],'| removed',old,'|',run('git','diff','--stat',UP,'HEAD',cwd=W).split('\n')[-1]); out.append(dict(pr=pr,cell=cell,branch=br,old=h,new=run('git','rev-parse','HEAD',cwd=W),removed=old,added=new,n=n,rs=rs))
json.dump(out,open('staged.json','w'),indent=1)
