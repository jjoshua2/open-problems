"""Write the AI model name into the eight open 21x21 Ising entries and the periodic 16x16 one on their submission branches. Run by jjoshua2, with gh signed in.
Usage: python3 finish21.py "AI MODEL NAME" [--dry]      It can be run again; it opens no pull request and prints the nine pages to open."""
import sys, json, base64, subprocess, urllib.parse as U
R = 'jjoshua2/open-problems'; name = sys.argv[1]; dry = '--dry' in sys.argv; DATE = '2026-12-24'
E = {'2': (-2.452194235, 1.64e-07, -2.45219), '2.5': (-2.773464624, 2.83e-07, -2.77346), '2.8': (-3.007376501, 5.89e-07, -3.00737), '2.9': (-3.092937066, 7.81e-07, -3.09287), '3': (-3.182494151, 4.41e-07, -3.18243), '3.1': (-3.274079021, 2.55e-07, -3.27406), '3.2': (-3.366728873, 1.79e-07, -3.36672), '3.5': (-3.648733241, 1.24e-07, -3.64873)}      # field: energy per site, error bar, listed value
P = 'periodic 16x16, h = 3.05'
def iid(h): return 'TFIsing/square_256_P_3.05' if h == P else f'TFIsing/square_441_O_{h}'
def gh(*a, **k): return subprocess.run(['gh', *a], check=True, text=True, stdout=subprocess.PIPE, **k).stdout
def get(path, br): f = json.loads(gh('api', f'repos/{R}/contents/{path}?ref={br}')); return base64.b64decode(f['content']).decode(), f['sha']
def put(path, br, new, sha, msg):
    if dry: print('would change', br, path); return
    gh('api', '-X', 'PUT', f'repos/{R}/contents/{path}', '--input', '-', input=json.dumps(dict(message=msg, content=base64.b64encode(new.encode()).decode(), sha=sha, branch=br)))
def body(h):
    if h == P: return f"""**Instance:** {iid(h)}
**System:** Jastrow with learned filters (Claude Code)
**AI involvement:** ai
**AI model and harness:** as named in `metadata.yaml`, Claude Code

A positive, translation-invariant state, a Jastrow factor plus a small function of 16 learned 7x7 filters with 1150 parameters in all, gives -829.34091 +- 0.00011 in the total, or -3.2396129 +- 4.3e-07 per site. The listed value is -829.32941 +- 0.00051 (aCNN, Wang, Wu, He and Lu 2024), so this is 0.0115 lower, 22 combined standard errors. Both seeds of `op_verify.py score` qualify, with status `warn` for a split R-hat of 1.013 and 1.015, and `combine` reports a new record. The verifier had the warm-up fix of its pull request 4, and the state was loaded as a compiled library that matches the JAX state to 2e-6 in log psi.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py score`, `combine` and `logpsi-check`.
- [x] It replaces no earlier entry of ours.
"""
    e, s, bar = E[h]; tie = ' That is within the rounding of the listed value, so in physical terms the two agree.' if bar - e < 5e-6 else ''
    return f"""**Instance:** TFIsing/square_441_O_{h}
**System:** Jastrow with learned filters (Claude Code)
**AI involvement:** ai
**AI model and harness:** as named in `metadata.yaml`, Claude Code

A positive state, a Jastrow factor plus a small function of 16 learned 7x7 filters, gives {e:.7f} +- {s:.1e} per site. The listed value is {bar:.5f} (full update, Lubasch, Cirac and Banuls 2014), so this is {bar - e:.1e} lower.{tie} The energy is our own sampling from random starts, two seeds. We did not run `op_verify.py score` at this size for lack of computing power, but our local energies match the verifier's code on the same samples and `logpsi-check` passes.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.
- [x] It replaces no earlier entry of ours.
"""
def page(h):
    br = 'submit-tfising-256-p-h3p05-jastrow-filter' if h == P else f"submit-tfising-441-h{h.replace('.', 'p')}-jastrow-filter"
    return br, f'https://github.com/quantum-many-body-leaderboard/open-problems/compare/main...jjoshua2:open-problems:{br}?quick_pull=1&title=' + U.quote(f'{iid(h)}: Jastrow state with learned filters', safe='') + '&body=' + U.quote(body(h), safe='')
if __name__ == '__main__':
    for h in [*E, P]:
        br, _ = page(h); m = f'submissions/{iid(h)}/{DATE}_jjoshua2_jastrow-filter/metadata.yaml'
        t, sha = get(m, br); new = t.replace('ai_model: "FILL IN"', f'ai_model: {json.dumps(name)}')
        if new != t: put(m, br, new, sha, 'Name the AI model')
        t, sha = get('agents.json', br)
        if name not in json.loads(t)['models']:
            a = t.index('"models": {') + len('"models": {'); put('agents.json', br, t[:a] + f'\n    {json.dumps(name)}: [],' + t[a:], sha, 'List the AI model')
        print('Ready:', br, flush=True)
    print('\nNow press Create pull request on each page:'); [print(f'\n{h if h == P else "h = " + h}:\n' + page(h)[1]) for h in [*E, P]]
