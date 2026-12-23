"""Publish scored J1-J2 states for their leaderboard entries. Run by jjoshua2, with gh signed in.
Usage: python finish.py "AI MODEL NAME" ENTRY [ENTRY ...]        ENTRY is a name in entries.json next to this script
It asks nothing on the way, and can be run again if it stops.
Needs Python 3.11 or later with numpy and h5py 3.16.0 (Linux or WSL), and about 2 GB of disk.
1. builds the MPS file from the packed blocks and checks that it is the scored file, bit for bit
2. uploads it to a public release of the artifacts repository, jjoshua2/qmbl-artifacts
3. writes the AI model name into the entry on its submission branch
It opens no pull request."""
import sys,os,json,base64,subprocess,urllib.request
here=os.path.dirname(os.path.abspath(__file__)); R='jjoshua2/open-problems'; A='jjoshua2/qmbl-artifacts'; TAG='v2026.12-j1j2-su2-dmrg'
name=sys.argv[1]; todo=[json.load(open(f'{here}/entries.json'))[x] for x in sys.argv[2:]]
def gh(*a,**k): return subprocess.run(['gh',*a],check=True,text=True,stdout=subprocess.PIPE,**k).stdout
def api(path): return json.loads(gh('api',f'repos/{R}/{path}'))
def put(e,path,new,sha,msg):
    body=json.dumps(dict(message=msg,content=base64.b64encode(new.encode()).decode(),sha=sha,branch=e['branch']))
    gh('api','-X','PUT',f'repos/{R}/contents/{path}','--input','-',input=body)
def get(e,path):
    f=api(f"contents/{path}?ref={e['branch']}"); return base64.b64decode(f['content']).decode(),f['sha']
if subprocess.run(['gh','release','view',TAG,'-R',A],capture_output=True).returncode:
    gh('release','create',TAG,'-R',A,'--latest=false','--title','J1-J2 open-square DMRG states','--notes','Matrix product states for the open J1-J2 squares, in the qmbl-mps format of the leaderboard verifier. Apache-2.0.')
for e in todo:
    have=[a['name'] for a in json.loads(gh('release','view',TAG,'-R',A,'--json','assets'))['assets']]
    if e['asset'] not in have:
        if subprocess.run([sys.executable,f'{here}/build.py',f"{here}/packed/{e['packed']}",e['asset'],e['sha256']]).returncode: sys.exit(f"Stopped: {e['asset']} was not uploaded.")
        gh('release','upload',TAG,e['asset'],'-R',A); os.remove(e['asset'])
    print('Uploaded:',e['url'],flush=True)
    t,sha=get(e,e['metadata']); new=t.replace('ai_model: "FILL IN"',f'ai_model: "{name}"')
    if new!=t: put(e,e['metadata'],new,sha,'Name the AI model')
    t,sha=get(e,'agents.json'); m=json.loads(t)
    if name not in m['models']:
        a=t.index('"models": {')+len('"models": {'); put(e,'agents.json',t[:a]+f'\n    {json.dumps(name)}: [],'+t[a:],sha,'List the AI model')
    print('Ready:',e['branch'],flush=True)
print('\nAll done. Now press Create pull request on each page:'); [print(e['pr']) for e in todo]
