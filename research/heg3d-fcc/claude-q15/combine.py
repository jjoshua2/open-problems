# python combine.py NAME ROWS ROWS ... : one submission script and one text file for several batches made by batch.py
import sys,json,os
name,*B=sys.argv[1:]; Q='/home/claude/q15'; rows=[r for b in B for r in json.load(open(f'{Q}/out/rows_{b}.json'))]; S='/home/claude/q15b/research/heg3d-fcc/claude-q15/submit'
open(f'{S}/finish_{name}.py','w').write(open(Q+'/finish_template.py').read().replace('@@DOC@@',f'the {len(rows)} fcc electron gas entries').replace('@@E@@',json.dumps([{k:r[k] for k in ('branch','meta','title','body')} for r in rows],indent=1)))
T=f"# {len(rows)} leaderboard entries: 3D electron gas, fcc cell\n\nEverything below becomes public on the leaderboard under jjoshua2 once the pull requests are created. Code and weights are already on the fork. Each row passed two full runs with different seeds. The runs used the verifier's own rules and statistics with our C++ code doing the sampling, and the unmodified verifier was not run.\n\n| Electrons | rs | Ours, hartree per electron | Listed | Lower by, microhartree |\n|---|---|---|---|---|\n"
T+=''.join(f"| {r['title'].split(', ',1)[1].split(', rs')[0]} | {r['d']} | {r['e']:.8f} ± {r['s']:.8f} | {r['bar']} | {r['low']} |\n" for r in rows)
T+="\nIn each entry's `metadata.yaml`, `FILL IN` becomes the AI model name given in the command.\n"
for r in rows: T+=f"\n---\n\n# {r['title']}\n\nBranch `{r['branch']}`, folder `{os.path.dirname(r['meta'])}`\n\n## Pull request description\n\n{r['body']}\n## README.md\n\n````markdown\n{r['rd']}````\n\n## metadata.yaml\n\n```yaml\n{r['md']}```\n"
open(f'/mnt/project-files/heg3d-fcc-entries/{name}-entries.md','w').write(T); print(len(rows),len(T))
