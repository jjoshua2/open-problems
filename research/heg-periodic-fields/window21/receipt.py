# SPDX-License-Identifier: Apache-2.0
"""Archive a passing research or unmodified upstream pair, checking its provenance."""
from pathlib import Path
import hashlib
import json
import shutil
import sys

ROOT=Path('work/window21')
OUT=Path('window21/data')
REV='9d3ac1701450cee06016a8e7cb9c863ca7537dc0'
CURVATURE='c33ce403b20e71c6776f03eab727efa4cd9f1f0a'
PLAIN='248067cfa4da20afa2d92c50c1670c1254aa2b9b'
UPSTREAM='83528b6fd8fe40032b6ff8f5d33c30b8a3db42be'


def sha(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def archive(name,relative,state,file,seeds,upstream=False,reference=None,plain=False):
    src=ROOT/relative
    out=OUT/name
    resources=[json.loads(s) for s in src.with_suffix('.resources').read_text().splitlines()]
    assert resources[-1]['code']==0 and not resources[-1]['RSSlimitStop']
    assert resources[-1]['peakB']<8.3e9
    summary=read(src/'summary.json')
    mode='local upstream' if upstream else 'research'
    assert summary['passed'] and summary['mode']==mode and not summary['problems']
    entry=read(src/'entry.json')
    plan=read(src/'plan.json')
    assert plan['seeds']==seeds and len(set(seeds))==2 and plan['mode']==mode
    if reference:
        assert plan['reference_sha256']==sha(reference)
    assert entry['verified'] and entry['second_sampler']
    assert len(entry['measurements'])==2
    tags=['first','second']
    paths=['summary.json','entry.json','plan.json']
    ids=[]
    instance=read(OUT/'instance30.json')
    digest=hashlib.sha256(json.dumps(instance,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    provenance=plan['provenance']
    expected=PLAIN if plain else CURVATURE if name=='pairstarFine' else REV
    assert provenance['verifier_commit']==(UPSTREAM if upstream else expected)
    if plain:
        assert not upstream and provenance['speedups']=='off'
        assert provenance['heg_crowding'] is True and 'heg_workers' not in provenance
        assert '--plain' in resources[0]['argv']
    assert provenance['instance_sha256']==digest
    assert provenance['checkpoint_sha256']==sha(file) and provenance['state_file_sha256']==sha(state)
    assert provenance['kernel_sha256'] is None
    for i,(tag,seed) in enumerate(zip(tags,seeds)):
        card=read(src/(tag+'.json'))
        assert (card['seed'],card['variant'],card['n_samples'],card['n_steps'],
                card['qualified'],card['n_chains'])==(seed,tag,65536,512,True,128)
        assert card['n_burn'] >= [2000,42000][i] and card['state_hash']
        assert card['instance_id']==entry['instance_id']==instance['instance_id']
        if upstream:
            assert 'research' not in card
        else:
            assert card['research']==provenance and card['full_budget']
            if plain:
                assert entry['claim_ready'] and not entry.get('accelerated_pair')
                assert not card.get('heg_kernel') and not card.get('speedups',{}).get('heg_kernel',{}).get('used')
                assert card.get('heg_workers',1)==1 and len(summary['crowded_starts'])==2
                crowd=card['heg_crowding']
                assert crowd['verdict'] in ('clear','borderline','not run')
                assert summary['crowded_starts'][i]=={k:crowd[k] for k in ('verdict','detail')}
                gate,=[g for g in card['physics_gates'] if g['name']=='crowded_starts']
                assert gate['verdict']==crowd['verdict']
                print(tag,crowd,card.get('speedups'))
            else:
                assert card['heg_workers']==provenance['heg_workers']==3
        assert len(card['physics_gates'])==(10 if plain else 9)
        assert all(s['pass'] for s in card['physics_gates'])
        assert all(card[k]==v for k,v in entry['measurements'][i].items())
        paths.append(tag+'.json')
        ids.append(card['state_hash'])
    assert len(set(ids))==1
    logs={k:(src/k).read_text() for k in ['first.log','second.log','logpsi.log']
          if (src/k).is_file()}
    if reference:
        assert 'logpsi.log' in logs
    if 'logpsi.log' in logs:
        assert json.loads(logs['logpsi.log'])['pass']
    out.mkdir(exist_ok=True)
    for p in paths:
        if (out/p).exists():
            assert sha(src/p)==sha(out/p)
        else:
            shutil.copyfile(src/p,out/p)
    meta=dict(logs=logs,resourceStart=resources[0],resourceEnd=resources[-1],
              hashes={k:sha(src/k) for k in paths})
    if (out/'audit.json').exists():
        assert read(out/'audit.json')==meta
    else:
        (out/'audit.json').write_text(json.dumps(meta,indent=1)+'\n')
    print(name,summary['energy_per_site']*1e6,summary['sigma_per_site']*1e6,
          summary['agreement_sigmas'],summary['warnings'])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    if sys.argv[1]=='pr38':
        archive('pair38','pr38/pair',ROOT/'pr38/state.py',ROOT/'pr38/params.npz',[2026122701,2026122702])
    else:
        args=sys.argv[1:]
        upstream=args[0]=='--upstream'
        plain=args[0]=='--plain'
        if upstream or plain:
            args=args[1:]
        name=args[0]
        seeds=list(map(int,args[1:]))
        assert len(seeds)==2
        state=ROOT/'rounds/state.py'
        if (Path('window21')/(name+'.py')).exists():
            state=Path('window21')/(name+'.py')
        mode='upstream' if upstream else 'pair'
        archive(('plain' if plain else mode)+name,name+mode+str(seeds[0]),state,OUT/(name+'.npz'),seeds,
                upstream,OUT/(name+'ref.npz'),plain)
