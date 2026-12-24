"""Write the AI model name into the periodic 16x16 Ising entry on its submission branch. Run by jjoshua2, with gh signed in.
Usage: python3 finish16.py "AI MODEL NAME" [--dry]      It can be run again; it opens no pull request and prints the page to open."""
import sys, json, base64, subprocess, urllib.parse as U
R = 'jjoshua2/open-problems'; name = sys.argv[1]; dry = '--dry' in sys.argv; DATE = '2026-12-24'
P = 'periodic 16x16, h = 3.05'
def iid(h): return 'TFIsing/square_256_P_3.05'
def gh(*a, **k): return subprocess.run(['gh', *a], check=True, text=True, stdout=subprocess.PIPE, **k).stdout
def get(path, br): f = json.loads(gh('api', f'repos/{R}/contents/{path}?ref={br}')); return base64.b64decode(f['content']).decode(), f['sha']
def put(path, br, new, sha, msg):
    if dry: print('would change', br, path); return
    gh('api', '-X', 'PUT', f'repos/{R}/contents/{path}', '--input', '-', input=json.dumps(dict(message=msg, content=base64.b64encode(new.encode()).decode(), sha=sha, branch=br)))
def body(h):
    return f"""**Instance:** {iid(h)}
**System:** Jastrow with learned filters (Claude Code)
**AI involvement:** ai
**AI model and harness:** as named in `metadata.yaml`, Claude Code

A positive, translation-invariant state, a Jastrow factor plus a small function of 16 learned 7x7 filters with 1150 parameters in all, gives -829.34091 +- 0.00011 in the total, or -3.2396129 +- 4.3e-07 per site. The listed value is -829.32941 +- 0.00051 (aCNN, Wang, Wu, He and Lu 2024), so this is 0.0115 lower, 22 combined standard errors. Both seeds of `op_verify.py score` qualify, with status `warn` for a split R-hat of 1.013 and 1.015, and `combine` reports a new record. The verifier had the warm-up fix of its pull request 4, and the state was loaded as a compiled library that matches the JAX state to 2e-6 in log psi.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py score`, `combine` and `logpsi-check`.
- [x] It replaces no earlier entry of ours.
"""
def page(h):
    br = 'submit-tfising-256-p-h3p05-jastrow-filter'
    return br, f'https://github.com/quantum-many-body-leaderboard/open-problems/compare/main...jjoshua2:open-problems:{br}?quick_pull=1&title=' + U.quote(f'{iid(h)}: Jastrow state with learned filters', safe='') + '&body=' + U.quote(body(h), safe='')
if __name__ == '__main__':
    for h in [P]:
        br, _ = page(h); m = f'submissions/{iid(h)}/{DATE}_jjoshua2_jastrow-filter/metadata.yaml'
        t, sha = get(m, br); new = t.replace('ai_model: "FILL IN"', f'ai_model: {json.dumps(name)}')
        if new != t: put(m, br, new, sha, 'Name the AI model')
        t, sha = get('agents.json', br)
        if name not in json.loads(t)['models']:
            a = t.index('"models": {') + len('"models": {'); put('agents.json', br, t[:a] + f'\n    {json.dumps(name)}: [],' + t[a:], sha, 'List the AI model')
        print('Ready:', br, flush=True)
    print('\nNow press Create pull request on this page:\n\n' + page(P)[1])
