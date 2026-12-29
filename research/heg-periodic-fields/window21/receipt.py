# SPDX-License-Identifier: Apache-2.0
"""Preserve both research cards and verify the source, parameters and instance."""
from pathlib import Path
import hashlib
import json
import shutil
import sys

ROOT=Path('work/window21')
OUT=Path('window21/data')
REV='9d3ac1701450cee06016a8e7cb9c863ca7537dc0'


def sha(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def archive(name,relative,state,file,seeds):
    src=ROOT/relative
    out=OUT/name
    resources=[json.loads(s) for s in src.with_suffix('.resources').read_text().splitlines()]
    assert resources[-1]['code']==0 and not resources[-1]['RSSlimitStop']
    assert resources[-1]['peakB']<8.3e9
    summary=read(src/'summary.json')
    assert summary['passed'] and summary['mode']=='research'
    entry=read(src/'entry.json')
    plan=read(src/'plan.json')
    assert plan['seeds']==seeds
    tags=['first','second']
    paths=['summary.json','entry.json','plan.json']
    ids=[]
    instance=read(OUT/'instance30.json')
    digest=hashlib.sha256(json.dumps(instance,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    for i,(tag,seed) in enumerate(zip(tags,seeds)):
        card=read(src/(tag+'.json'))
        assert (card['seed'],card['variant'],card['n_samples'],card['full_budget'],
                card['qualified'],card['n_chains'])==(seed,tag,65536,True,True,128)
        assert card['instance_id']==entry['instance_id']==instance['instance_id']
        r=card['research']
        assert r['verifier_commit']==REV and r['instance_sha256']==digest
        assert r['checkpoint_sha256']==sha(file) and r['state_file_sha256']==sha(state)
        assert r['kernel_sha256'] is None
        assert card['heg_workers']==r['heg_workers']==3
        assert all(s['pass'] for s in card['physics_gates'])
        assert all(card[k]==v for k,v in entry['measurements'][i].items())
        paths.append(tag+'.json')
        ids.append(card['state_hash'])
    assert len(set(ids))==1
    logs={k:(src/k).read_text() for k in ['first.log','second.log','logpsi.log']
          if (src/k).is_file()}
    if 'logpsi.log' in logs:
        assert json.loads(logs['logpsi.log'])['pass']
    out.mkdir()
    for p in paths:
        shutil.copyfile(src/p,out/p)
    meta=dict(logs=logs,resourceStart=resources[0],resourceEnd=resources[-1],
              hashes={k:sha(src/k) for k in paths})
    (out/'audit.json').write_text(json.dumps(meta,indent=1)+'\n')
    print(name,summary['energy_per_site']*1e6,summary['sigma_per_site']*1e6,
          summary['agreement_sigmas'],summary['warnings'])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    if sys.argv[1]=='pr38':
        archive('pair38','pr38/pair',ROOT/'pr38/state.py',ROOT/'pr38/params.npz',[2026122701,2026122702])
    else:
        name=sys.argv[1]
        seeds=list(map(int,sys.argv[2:]))
        assert len(seeds)==2
        state=ROOT/'rounds/state.py'
        if (Path('window21')/(name+'.py')).exists():
            state=Path('window21')/(name+'.py')
        archive('pair'+name,name+'pair'+str(seeds[0]),state,OUT/(name+'.npz'),seeds)
