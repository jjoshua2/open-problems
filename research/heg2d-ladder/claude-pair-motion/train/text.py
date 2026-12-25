"""text.py OUT CELL... : full public text of the updates in one file, after the leaderboard's own format check"""
import sys,json,glob,subprocess,shutil,os,re,hashlib,urllib.request
import subprocess as sp
out,cells=sys.argv[1],sys.argv[2:];I=json.load(open('info.json'));T='/home/claude/mg/text';subprocess.run(['git','-C',T,'clean','-fdq','submissions'],check=False);t='';rows=[]
for c in cells:
    d=glob.glob(f'/mnt/project-files/heg2d-ib/entry-pm/{c}/submissions/HEG2D/*/*')[0];shutil.copytree(f'/mnt/project-files/heg2d-ib/entry-pm/{c}/submissions',T+'/submissions',dirs_exist_ok=True);m=open(d+'/metadata.yaml').read();u=re.search(r'checkpoint_url: "(.*)"',m)[1];h=re.search(r'sha256: "(.*)"',m)[1];assert hashlib.sha256(urllib.request.urlopen(u).read()).hexdigest()==h
    rows.append(f"| #{I[c]['pr']} | {d.split('/')[-2]} | {re.search(r'energy_per_site: (.*)',m)[1]} +- {re.search(r'sigma_per_site: (.*)',m)[1]} | `{I[c]['branch']}` | {d.split('/')[-1]} |")
    t+=f"\n---\n\n## #{I[c]['pr']}: README.md\n\n````markdown\n{open(d+'/README.md').read().strip()}\n````\n\n## #{I[c]['pr']}: metadata.yaml\n\n```yaml\n{m.strip()}\n```\n"
v=subprocess.run(['node','scripts/validate.mjs'],cwd=T,env={**os.environ,'QMBL_DIR':'/home/claude/qmbl'},capture_output=True,text=True);print(v.stdout[-300:],v.stderr[-500:])
open(out,'w').write('# Pair-motion updates, full text\n\nNothing here is published. Each update removes the old entry folder and adds the new one (README.md, log.txt, metadata.yaml; the log holds the program output of both runs), and puts our shared list of AI names into agents.json, which the leaderboard asks for when a name is new. Code and weights are already public on our fork, and the weight files download with the stated hash. The leaderboard\'s own format check '+('passes' if v.returncode==0 else 'FAILS')+'.\n\n| Pull request | System | New energy, Ha per electron | Branch on the fork | Folder added |\n|---|---|---|---|---|\n'+'\n'.join(rows)+'\n'+t)
