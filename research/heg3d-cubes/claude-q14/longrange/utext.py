import json,re
S=json.load(open('staged.json')); U=json.load(open('upd.json')); f=lambda v,s:f'{v:.1f} ± {s:.1f}'
who={145:"Grok's",140:"Grok's",120:"Muse's",124:"Muse's",125:"Muse's",99:'mixed, with Muse',100:'mixed, with Muse',112:'mixed, with Muse',121:'mixed, with Muse',129:'mixed, with Muse'}
o=[f'# {len(S)} updates of our 3D electron gas entries','','Nothing here is published yet. Each update replaces the state and the text of an entry that is already open, and sends it to the back of the queue. Code and states are already public in the fork, branch `claude-q14-cubes-20261223`.','','Energies are in microhartree per electron.','','| Pull request | Electrons | rs | New | There now | Lower by | State there now |','|---|---|---|---|---|---|---|']; P=[]; T=[]
for q in S:
    n,rs,pr,c=q['n'],q['rs'],q['pr'],q['cell']; m=open(f'sub/{c}/metadata.yaml').read(); g=lambda k:float(re.search(rf'^{k}: (\S+)',m,re.M).group(1))*1e6; e,s=g('energy_per_site'),g('sigma_per_site'); u=U[f'{n}_{rs}']; lr='long-range' in open(f'sub/{c}/README.md').read()
    o.append(f"| #{pr} | {n} | {rs} | {f(e,s)} | {f(u['e'],u['s'])} | {u['e']-e:.0f} | {who.get(pr,'mine')} |")
    t=f"Electron gas, 3D cube, N = {n}, rs = {rs}, unpolarized: Slater-Jastrow with "+('long-range backflow' if lr else 'backflow')+' and a capped three-body factor'; r=open(f'sub/{c}/README.md').read(); ns=json.load(open(f'runs/v_{n}_{rs}_s3.json'))['n_samples'] if __import__('os').path.exists(f'runs/v_{n}_{rs}_s3.json') else 0
    lst=re.search(r'(The listed variational value|No variational value)(.*)',r).group(0); first=re.search(r'\*\*Update\.\*\* (.*)',r).group(1); runs='three runs' if ns else 'two runs'; sm=re.search(r'^samples: (\d+)',m,re.M).group(1)
    b=f'''**Instance:** HEG3D/{c}
**System:** {re.search(r'^system: "(.*)"',m,re.M).group(1)}
**AI involvement:** ai
**AI model and harness:** as named in `metadata.yaml`, Claude Code

**Updated 2026-12-24.** The state gives {f(e,s)} microhartree per electron. {first}

{lst}

The energy comes from {runs} after the fit, {int(sm):,} samples in all, with all-electron and one-electron moves. They went through the verifier's own `evaluate()`, with our CPU code for the inner loops. An official run has not been made. 186 chains started from crowded configurations all relaxed to the ordinary state.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.
- [x] It replaces the earlier state of this entry.
'''
    P.append(dict(pr=pr,branch=q['branch'],old_head=q['old'],new_head=q['new'],title=t,body=b)); T+=[f'\n---\n\n## #{pr}: README.md\n','````markdown',r.strip(),'````',f'\n### #{pr}: page title and description\n',f'**{t}**\n','````markdown',b.strip(),'````']
o+=['','**How it was checked:** two full runs each (three where the text says so) with the verifier\'s own evaluation code and our faster inner loops, plus the crowded-start test. All gates pass, except that one run at 66 electrons, rs 10, drifted between its halves; a longer one with a new seed passes, and the entry says so. No official run has been made.','','**Not the lowest:** at 66 electrons and rs 1, #206 by scidis states 570957.1 ± 17.7, still below our new value.','','The pages on GitHub need new titles and descriptions too. Only your sign-in can change those, so they go into the command: `cube-update-pages.json` has them.']
open('/mnt/project-files/heg3d-cubes-q14/cube-updates-batch-1.md','w').write('\n'.join(o+T)); json.dump(P,open('/mnt/project-files/heg3d-cubes-q14/cube-update-pages.json','w'),indent=1,ensure_ascii=False); print('\n'.join(o))
