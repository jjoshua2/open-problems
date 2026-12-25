"""Publish the cylinder entries. Run by jjoshua2, with gh signed in.
Usage: python3 finish.py "AI MODEL NAME" [--dry] [ENTRY ...]        ENTRY is a name in entries.json next to this script; none: all
It asks nothing on the way, and can be run again if it stops: it does only what is missing. Needs Python 3.11 or later with numpy and h5py 3.16.0,
and 3 GB of disk for each entry.
1. builds each MPS file from its packed blocks and checks that it is the scored file, bit for bit
2. uploads it to a public release of the artifacts repository, jjoshua2/qmbl-artifacts
3. writes the AI model name into the entry on its submission branch; for a better state of a live entry, writes its new files there
4. opens its pull request on the leaderboard, or gives the open one its new title and text
--dry: checks the files, the branches and the name, and changes nothing"""
import sys, os, json, base64, subprocess
here = os.path.dirname(os.path.abspath(__file__)); R = 'jjoshua2/open-problems'; A = 'jjoshua2/qmbl-artifacts'
U = 'quantum-many-body-leaderboard/open-problems'; TAG = 'v2026.12-cylinder-dmrg'
arg = [a for a in sys.argv[1:] if a != '--dry']; dry = '--dry' in sys.argv
if not arg: sys.exit(__doc__)
E = json.load(open(f'{here}/entries.json')); name = arg[0]; todo = [E[x] for x in (arg[1:] or E)]
def gh(*a, **k): return subprocess.run(['gh', *a], check=True, text=True, stdout=subprocess.PIPE, **k).stdout
def get(e, path):
    f = json.loads(gh('api', f"repos/{R}/contents/{path}?ref={e['branch']}")); return base64.b64decode(f['content']).decode(), f['sha']
def is_open(e): return json.loads(gh('api', f"repos/{U}/pulls?state=open&head=jjoshua2:{e['branch']}"))
for e in todo:                                             # an update goes to whichever of its branches has the open pull request
    if 'branches' in e: e['branch'] = next((b for b in e['branches'] if is_open({'branch': b})), e['branches'][0])
    if name not in json.loads(get(e, 'agents.json')[0])['models']: sys.exit(f'Stopped: "{name}" is not a model name in agents.json.')
    t = open(f"{here}/{e['files'][e['metadata']]}").read() if 'files' in e else get(e, e['metadata'])[0]
    if e['sha256'] not in t or f"/{TAG}/{e['asset']}" not in t: sys.exit(f"Stopped: the entry on {e['branch']} names another file.")
if not dry and subprocess.run(['gh', 'release', 'view', TAG, '-R', A], capture_output=True).returncode:
    gh('release', 'create', TAG, '-R', A, '--latest=false', '--title', 'Cylinder DMRG states', '--notes',
       'Matrix product states for lattice cylinders, in the qmbl-mps format of the leaderboard verifier. Apache-2.0.')
have = [] if dry else [a['name'] for a in json.loads(gh('release', 'view', TAG, '-R', A, '--json', 'assets'))['assets']]
for e in todo:
    if e['asset'] not in have:
        if subprocess.run([sys.executable, f'{here}/build.py', f"{here}/packed/{e['packed']}", e['asset'], e['sha256']]).returncode: sys.exit(f"Stopped: {e['asset']} is not the scored file.")
        if not dry: gh('release', 'upload', TAG, e['asset'], '-R', A)
        os.remove(e['asset'])
    if dry: print('Checked:', e['asset'], e['branch'], 'already open' if is_open(e) else 'would open', flush=True); continue
    for path in e.get('files', [e['metadata']]):
        t, sha = get(e, path); new = open(f"{here}/{e['files'][path]}").read() if 'files' in e else t; new = new.replace('ai_model: "FILL IN"', f'ai_model: "{name}"')
        if new != t:
            body = json.dumps(dict(message='Better state' if 'files' in e else 'Name the AI model', content=base64.b64encode(new.encode()).decode(), sha=sha, branch=e['branch']))
            gh('api', '-X', 'PUT', f"repos/{R}/contents/{path}", '--input', '-', input=body)
    p = is_open(e)
    if p and (p[0]['title'], p[0]['body']) != (e['title'], e['body']): gh('api', '-X', 'PATCH', f"repos/{U}/pulls/{p[0]['number']}", '--input', '-', input=json.dumps(dict(title=e['title'], body=e['body'])))
    url = p[0]['html_url'] if p else json.loads(gh('api', '-X', 'POST', f'repos/{U}/pulls', '--input', '-', input=json.dumps(dict(title=e['title'], body=e['body'], head=f"jjoshua2:{e['branch']}", base='main'))))['html_url']
    print('Open:', url, flush=True)
print('\nPractice run only, nothing changed.' if dry else '\nAll done.')
