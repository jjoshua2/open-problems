"""Write the AI model name into the six 11x11 Ising entries on their submission branches. Run by jjoshua2, with gh signed in.
Usage: python3 finish.py "AI MODEL NAME" [--dry]      It can be run again; it opens no pull request and prints the six pages to open."""
import sys, json, base64, subprocess, urllib.parse as U
R = 'jjoshua2/open-problems'; name = sys.argv[1]; dry = '--dry' in sys.argv
E = {'2': (-2.4007601033, -2.40076), '2.5': (-2.7424363534, -2.74243), '3.1': (-3.2645742447, -3.26457), '3.2': (-3.3578535410, -3.35785), '3.5': (-3.6411613406, -3.64116), '4': (-4.1207113632, -4.12071)}
def gh(*a, **k): return subprocess.run(['gh', *a], check=True, text=True, stdout=subprocess.PIPE, **k).stdout
def get(path, br): f = json.loads(gh('api', f'repos/{R}/contents/{path}?ref={br}')); return base64.b64decode(f['content']).decode(), f['sha']
def put(path, br, new, sha, msg):
    if dry: print('would change', br, path); return
    gh('api', '-X', 'PUT', f'repos/{R}/contents/{path}', '--input', '-', input=json.dumps(dict(message=msg, content=base64.b64encode(new.encode()).decode(), sha=sha, branch=br)))
def body(h):
    e, bar = E[h]; tie = '' if h == '2.5' else ' That is within the rounding of the listed value, so in physical terms the two agree.'
    return f"""**Instance:** TFIsing/square_121_O_{h}
**System:** Parity-conserving DMRG (Claude Code)
**AI involvement:** ai
**AI model and harness:** as named in `metadata.yaml`, Claude Code

A matrix product state of bond dimension 768 gives {e:.10f} per site. The listed value is {bar:.5f} (full update, Lubasch, Cirac and Banuls 2014), so this is {abs(e - bar):.1e} lower.{tie} Two runs of `mps-score` (v1.14.3) contract the file exactly, agree, and pass every gate.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] MPS file, so `logpsi-check` is not needed.
- [x] It replaces no earlier entry of ours.
"""
def page(h):
    br = f"submit-tfising-121-h{h.replace('.', 'p')}-z2-dmrg"
    return br, f'https://github.com/quantum-many-body-leaderboard/open-problems/compare/main...jjoshua2:open-problems:{br}?quick_pull=1&title=' + U.quote(f'TFIsing/square_121_O_{h}: parity-conserving DMRG, bond dimension 768', safe='') + '&body=' + U.quote(body(h), safe='')
if __name__ == '__main__':
    for h in E:
        br, _ = page(h); m = f'submissions/TFIsing/square_121_O_{h}/2026-12-23_jjoshua2_z2-dmrg/metadata.yaml'
        t, sha = get(m, br); new = t.replace('ai_model: "FILL IN"', f'ai_model: {json.dumps(name)}')
        if new != t: put(m, br, new, sha, 'Name the AI model')
        t, sha = get('agents.json', br)
        if name not in json.loads(t)['models']:
            a = t.index('"models": {') + len('"models": {'); put('agents.json', br, t[:a] + f'\n    {json.dumps(name)}: [],' + t[a:], sha, 'List the AI model')
        print('Ready:', br, flush=True)
    print('\nNow press Create pull request on each page:'); [print(f'\nh = {h}:\n' + page(h)[1]) for h in E]
