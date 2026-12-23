"""Publish a scored J1-J2 state for its leaderboard entry. Run by the owner of the fork, with gh signed in.
Usage: python finish.py ENTRY        ENTRY is a name in entries.json next to this script
Needs Python 3.11 or later with numpy and h5py 3.16.0 (Linux or WSL), and about 2 GB of disk.
1. builds the MPS file from the packed blocks and checks that it is the scored file, bit for bit
2. uploads it to a public release of the fork
3. asks for the AI model name and writes it into the entry on its submission branch
It opens no pull request."""
import sys,os,json,base64,subprocess,urllib.request
here=os.path.dirname(os.path.abspath(__file__)); R='jjoshua2/open-problems'; TAG='j1j2-su2-dmrg'
e=json.load(open(f'{here}/entries.json'))[sys.argv[1]]
def gh(*a,**k): return subprocess.run(['gh',*a],check=True,text=True,stdout=subprocess.PIPE,**k).stdout
def api(path): return json.loads(gh('api',f'repos/{R}/{path}'))
if subprocess.run([sys.executable,f'{here}/build.py',f"{here}/packed/{e['packed']}",e['asset'],e['sha256']]).returncode: sys.exit('Stopped: nothing was uploaded.')
if subprocess.run(['gh','release','view',TAG,'-R',R],capture_output=True).returncode:
    gh('release','create',TAG,'-R',R,'--target','q19-j1j2-states','--latest=false','--title','J1-J2 open-square DMRG states','--notes','Matrix product states for the open J1-J2 squares, in the qmbl-mps format of the leaderboard verifier. Apache-2.0.')
gh('release','upload',TAG,e['asset'],'-R',R); print('Uploaded:',e['url'])
name=input('AI model for the entry, as the leaderboard lists it (see agents.json): ').strip()
def put(path,new,sha,msg):
    body=json.dumps(dict(message=msg,content=base64.b64encode(new.encode()).decode(),sha=sha,branch=e['branch']))
    gh('api','-X','PUT',f'repos/{R}/contents/{path}','--input','-',input=body)
def get(path):
    f=api(f"contents/{path}?ref={e['branch']}"); return base64.b64decode(f['content']).decode(),f['sha']
t,sha=get(e['metadata']); new=t.replace('ai_model: "FILL IN"',f'ai_model: "{name}"')
if new!=t: put(e['metadata'],new,sha,'Name the AI model')
t,sha=get('agents.json'); m=json.loads(t)
if name not in m['models']:
    a=t.index('"models": {')+len('"models": {'); put('agents.json',t[:a]+f'\n    {json.dumps(name)}: [],'+t[a:],sha,'List the AI model')
print('Done. The entry is ready on branch',e['branch'])
