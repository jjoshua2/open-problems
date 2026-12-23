# python3 batch.py OUT.md CELL... : full text of several entry updates in one file, after the leaderboard's own format check
import sys,json,glob,subprocess,shutil,os,re
out,cells=sys.argv[1],sys.argv[2:]; I=json.load(open('/home/claude/refit/info.json')); T='/home/claude/vt/op'; subprocess.run(['git','-C',T,'clean','-fdq','submissions'],check=False)
R=[]
for c in cells:
    e=f'/mnt/project-files/heg2d-refits/{c}/entry'; H=re.search(r'tree/([0-9a-f]{40})/',open(glob.glob(e+'/submissions/HEG2D/*/*/README.md')[0]).read())[1]
    r=json.loads(subprocess.run(['python3','entry.py',c,'write',H],capture_output=True,text=True,check=True).stdout.strip().splitlines()[-1]); r['dir']=glob.glob(e+'/submissions/HEG2D/*/*')[0]; R.append(r); shutil.copytree(e+'/submissions',T+'/submissions',dirs_exist_ok=True)
v=subprocess.run(['node','scripts/validate.mjs'],cwd=T,env={**os.environ,'QMBL_DIR':'/home/claude/qmbl'},capture_output=True,text=True); print(v.stdout[-200:],v.stderr[-500:])
f=lambda a:a if isinstance(a,str) else f'{a[0]:.1f} +- {a[1]:.1f}'
t='# Entry updates, full text\n\nNothing here is published. For each pull request the change is the same: remove the old entry folder and add the new one (README.md, log.txt, metadata.yaml). Code and weights are already public on branch `claude-heg2d-refits-20261223`. The leaderboard\'s own format check '+('passes' if v.returncode==0 else 'FAILS')+' for all.\n\nEnergies in uHa per electron.\n\n| Pull request | System | New energy | Printed there now | What the old state really has | Value to beat |\n|---|---|---|---|---|---|\n'
for r in R: t+=f"| #{r['pr']} | {r['dir'].split('/')[-2]} | {f(r['new'])} | {f(r['old'])} | {f(r['packaged'])} | {f(r['target'])} |\n"
t+='\n| Pull request | Branch on the fork | Folder removed | Folder added |\n|---|---|---|---|\n'
for r in R: t+=f"| #{r['pr']} | `{I[r['cell']]['branch']}` | `{I[r['cell']]['folder']}` | `{r['dir'].split('/')[-1]}` |\n"
for r in R: t+=f"\n---\n\n## #{r['pr']}: README.md\n\n````markdown\n{open(r['dir']+'/README.md').read().strip()}\n````\n\n## #{r['pr']}: metadata.yaml\n\n```yaml\n{open(r['dir']+'/metadata.yaml').read().strip()}\n```\n\nThe log file repeats the README and adds the sampler output.\n"
open(out,'w').write(t); print(t[:1900])
