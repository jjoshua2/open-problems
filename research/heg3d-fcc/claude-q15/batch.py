# python batch.py CELL NU:ND "RS RS ..." NAME [push] : entry folders, one submission branch per entry on the fork, NAME-batch.md with the full text, finish_NAME.py for the account owner
import sys,os,subprocess,json,re,shutil,glob
c,u,ds,name=sys.argv[1:5]; push='push' in sys.argv; ready=next((x[6:] for x in sys.argv if x.startswith('ready=')),None); n=tuple(int(v) for v in u.split(':')); N=sum(n); py=sys.executable; Q='/home/claude/q15'; G='/home/claude/open-problems'; sh=lambda *a,cwd=Q:subprocess.run(a,cwd=cwd,check=True,capture_output=True,text=True).stdout.strip()
WAY="They were made with our fork's research verifier, which runs the Metropolis moves and the local energy in compiled C++ code and compares it with the packaged state. QMBL's own `score` was not run" if 'MKENTRY' in os.environ else "They use the verifier's `evaluate()` with the Metropolis moves and the local energy in our own C++ code, which was compared with the packaged state. The unmodified `score` was not run"
C=sh('git','rev-parse','HEAD',cwd='/home/claude/q15b'); rows=[]; day=__import__('os').environ.get('DAY','2026-12-25')
for d in ds.split():
    iid=f'fcc_{N}_P_{n[0]}_{n[1]}_{d}'; O=Q+'/out'
    if ready: shutil.rmtree(f'{O}/submissions/HEG3D/{iid}',ignore_errors=True); shutil.copytree(f'{ready}/submissions/HEG3D/{iid}',f'{O}/submissions/HEG3D/{iid}')
    else: print(sh(py,os.environ.get('MKENTRY','mkentry.py'),c,u,d,C))
    D=glob.glob(f'{O}/submissions/HEG3D/{iid}/*')[0]; rel=os.path.relpath(D,O)
    if ready: m=open(D+'/metadata.yaml').read(); assert m.count('ai_model: "Claude"')+m.count('ai_model: "FILL IN"')==1; open(D+'/metadata.yaml','w').write(m.replace('ai_model: "Claude"','ai_model: "FILL IN"'))
    rd=open(D+'/README.md').read(); md=open(D+'/metadata.yaml').read()
    e=float(re.search(r'energy_per_site: (\S+)',md)[1]); s=float(re.search(r'sigma_per_site: (\S+)',md)[1]); bar=re.search(r'The value to beat is (\S+), (VMC \(\w+\))',rd); low=re.search(r'so this is (\S+) microhartree',rd)[1]
    title=f'HEG3D fcc, {N} electrons'+('' if n[0]==n[1] else ', polarized' if n[1]==0 else f' ({n[0]} up, {n[1]} down)')+f', rs {d}: capped three-body Slater-Jastrow-backflow'
    body=f"""**Instance:** HEG3D/{iid}
**System:** Capped three-body Slater-Jastrow-backflow (Claude Code)
**AI involvement:** ai
**AI model and harness:** as named in `metadata.yaml`, Claude Code

The state gives {e:.8f} ± {s:.8f} hartree per electron. The listed value is {bar[1]}, {bar[2]} of Azadi and Drummond (2022), so this is {low} microhartree per electron lower. It is the combination of two accelerated runs on our own machine, one with each of the verifier's two samplers (all electrons move, one electron moves), 65,536 samples each. {WAY}, and QMBL has not measured this state.

One determinant of plane waves per spin at backflow coordinates, times pair terms, density waves and a three-electron term whose exponent is capped for each electron, so that crowded configurations gain no weight.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.
- [x] It replaces no earlier entry of ours.
"""
    br=f'submit-heg3d-fcc-{N}-{n[0]}-{n[1]}-rs{d}-capped-sjb-'+day.replace('-',''); rows.append(dict(branch=br,meta=rel+'/metadata.yaml',title=title,body=body,d=d,e=e,s=s,bar=bar[1],low=low,rd=rd,md=md))
    wt='/home/claude/sub/'+br
    if not os.path.isdir(wt): sh('git','worktree','add','-q','--force','-B',br,wt,'up-main',cwd=G)
    shutil.rmtree(wt+'/'+rel,ignore_errors=True); shutil.copytree(D,wt+'/'+rel); sh('git','add','-A',cwd=wt)
    if sh('git','status','--porcelain',cwd=wt): sh('git','commit','-qm',title+'\n\nCo-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>',cwd=wt)
    v=subprocess.run(['node','scripts/validate.mjs'],cwd=wt,env=dict(os.environ,QMBL_DIR='/home/claude/qmbl'),capture_output=True,text=True); print('  validate:',(v.stdout+v.stderr).strip()[-300:])
    if push: sh('git','push','-q','origin',f'HEAD:refs/heads/{br}',cwd=wt)
F=open(Q+'/finish_template.py').read().replace('@@DOC@@',f'the {N}-electron fcc entries').replace('@@E@@',json.dumps([{k:r[k] for k in ('branch','meta','title','body')} for r in rows],indent=1)); os.makedirs('/home/claude/q15b/research/heg3d-fcc/claude-q15/submit',exist_ok=True); open(f'/home/claude/q15b/research/heg3d-fcc/claude-q15/submit/finish_{name}.py','w').write(F)
T=f"# {len(rows)} leaderboard entries: 3D electron gas, fcc cell, {N} electrons\n\nEverything below becomes public on the leaderboard under jjoshua2 once each pull request is created. Code and weights are already on the fork.\n\n| rs | Ours, hartree per electron | Listed | Lower by, microhartree |\n|---|---|---|---|\n"+''.join(f"| {r['d']} | {r['e']:.8f} ± {r['s']:.8f} | {r['bar']} | {r['low']} |\n" for r in rows)
T+=f"\n## One command (signed in to gh)\n\nIt writes the AI model name into the entries and opens the pull requests. Put the model's name and version between the quotes. Without `--open` it opens nothing and prints a page for each entry, where you press **Create pull request**.\n\n```\ngh api \"repos/jjoshua2/open-problems/contents/research/heg3d-fcc/claude-q15/submit/finish_{name}.py?ref=claude-q15-fcc-20261223\" -H \"Accept: application/vnd.github.raw\" > finish_{name}.py && python3 finish_{name}.py \"AI MODEL NAME\" --open\n```\n"
for r in rows: T+=f"\n---\n\n# {r['title']}\n\nBranch `{r['branch']}`, folder `{os.path.dirname(r['meta'])}`\n\n## Pull request description\n\n{r['body']}\n## README.md\n\n````markdown\n{r['rd']}````\n\n## metadata.yaml\n\n```yaml\n{r['md']}```\n"
json.dump(rows,open(f'{Q}/out/rows_{name}.json','w'));os.makedirs('/mnt/project-files/heg3d-fcc-entries',exist_ok=True); open(f'/mnt/project-files/heg3d-fcc-entries/{name}-batch.md','w').write(T); print('written',len(T))
