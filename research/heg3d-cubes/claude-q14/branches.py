# python branches.py TAG "N RS" ... : one submission branch per entry on the fork, plus the finish script and the text for M
import sys,json,os,shutil,subprocess as sp
UP='f021cf7c3e94a6da351464c5510c5f22e1819958'; W='/home/claude/sub_wt'; REPO='/home/claude/open-problems'; tag=sys.argv[1]; run=lambda *a,**k:sp.run(a,check=True,text=True,capture_output=True,**k).stdout
if not os.path.exists(W): run('git','worktree','add','--detach',W,UP,cwd=REPO)
E=[]; rows=[]
for c in sys.argv[2:]:
    n,rs=c.split(); m=int(n)//2; cell=f'sc_{n}_P_{m}_{m}_{rs}'; br=f'submit-heg3d-sc{n}-{rs}-sjb-three-body-20261224'; d=f'submissions/HEG3D/{cell}/2026-12-24_jjoshua2_sjb-capped-three-body'
    run('git','checkout','-q','-B',br,UP,cwd=W); os.makedirs(f'{W}/{d}',exist_ok=True)
    for f in ('README.md','log.txt','metadata.yaml'): shutil.copy(f'sub/{cell}/{f}',f'{W}/{d}/{f}')
    meta=open(f'{W}/{d}/metadata.yaml').read(); g=lambda k:float(next(l for l in meta.splitlines() if l.startswith(k)).split(':')[1]); e,s=g('energy_per_site')*1e6,g('sigma_per_site')*1e6; bar,sb=[1e6*v for v in json.load(open('bars.json'))[f'{n}_{rs}']]
    ns=[json.load(open(f'runs/v_{n}_{rs}_s{i}.json'))['n_samples'] for i in (1,2)]; ct=f'two runs of {ns[0]:,} samples' if ns[0]==ns[1] else f'two runs of {ns[0]:,} and {ns[1]:,} samples'
    gt='no gate failed' if not os.path.exists(f'runs/kp_{n}_{rs}_s1.json') else 'no gate failed in the end (one compares two kinetic-energy codes; it failed on 8 samples, from rounding noise, and passed on 64 of the same run)'
    # format check with a stand-in model name that agents.json already knows
    open(f'{W}/{d}/metadata.yaml','w').write(meta.replace('"FILL IN"','"gpt-oss-120b"')); v=sp.run(['node','scripts/validate.mjs'],cwd=W,text=True,capture_output=True,env=dict(os.environ,QMBL_DIR='/home/claude/qmbl')); print(cell,'validate',v.returncode,(v.stdout+v.stderr).strip()[-300:]); open(f'{W}/{d}/metadata.yaml','w').write(meta)
    title=f'Electron gas, 3D cube, N = {n}, rs = {rs}, unpolarized: Slater-Jastrow-backflow with a capped three-body factor'
    body=f'''**Instance:** HEG3D/{cell}
**System:** Slater-Jastrow-backflow + capped three-body Jastrow (Claude Code)
**AI involvement:** ai
**AI model and harness:** as named in `metadata.yaml`, Claude Code

The state gives {e:.1f} ± {s:.1f} microhartree per electron. The listed value is {bar:.0f} ± {sb:.0f} (Kwon, Ceperley and Martin 1998, Slater-Jastrow without backflow), so this is {bar-e:.0f} lower. It comes from {ct} after the fit, one with all-electron and one with one-electron moves. They went through the verifier's own `evaluate()`, with our CPU code for the inner loops, and {gt}. An official run has not been made.

The state is a product of plane-wave determinants of backflow coordinates, pair terms, plane-wave terms for charge and spin, and a three-body term that is capped for each electron. Without the cap such a term can hide weight where electrons crowd together, so we also started 186 chains from crowded configurations. All of them relaxed to the ordinary state.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.
- [x] It replaces no earlier entry of ours.
'''
    run('git','add','submissions',cwd=W); sp.run(['git','-c','user.name=Claude','-c','user.email=noreply@anthropic.com','commit','-qm',f'{title}\n\nCo-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>'],cwd=W,check=True); run('git','push','-q','-f','origin',f'{br}:refs/heads/{br}',cwd=W); h=run('git','rev-parse','HEAD',cwd=W).strip()
    E.append(dict(branch=br,meta=d+'/metadata.yaml',title=title,body=body)); rows.append((n,rs,e,s,bar,sb,h,cell))
src=run('git','show','origin/u12:research/hubbard-backflow/entry/finish_u12.py',cwd=REPO); a=src.index('E = json.loads(r"""')+len('E = json.loads(r"""'); b=src.index('""")',a)
src=src[:a]+json.dumps(E,indent=1,ensure_ascii=False)+src[b:]; src=src.replace('U = 12 entries','3D electron gas entries').replace('finish_u12.py',f'finish_heg3d_{tag}.py'); open(f'finish_heg3d_{tag}.py','w').write(src)
json.dump(rows,open(f'rows_{tag}.json','w'))
