# SPDX-License-Identifier: Apache-2.0
"""Consistency on the subsequently released memory-aware research pin."""
from compare import OUT,difference,run,pair,json,argparse

REV='986670bb285847f33a3fe917b9f64bea7a374723'

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--save',action='store_true')
    args=ap.parse_args()
    old=run(False)
    assert old==json.loads((OUT/'compare.json').read_bytes())
    seen={d['seed'] for v in old['pairs'].values() for d in v['cards']}
    current=pair('plain',OUT/'memory',seen,pin=REV,first=9122965,wrapper_pin=REV)
    result=dict(pair=current,differenceTo={k:difference(current['value'],old['pairs'][k]['value'])
                                           for k in ('plain','upstream','oldFine')})
    assert all(c['crowding']['verdict']=='clear' and c['kinetic']['n']==256 for c in current['cards'])
    assert all(abs(result['differenceTo'][k]['z'])<3 for k in ('plain','upstream'))
    print('memory',current['value'],current['agreement'],current['warnings'],result['differenceTo'])
    print('replicated bands',[k for k,b in current['heldOutBands'].items()
          if b['independent3'] and old['pairs']['plain']['heldOutBands'][k]['independent3']
          and b['first'][0]*old['pairs']['plain']['heldOutBands'][k]['first'][0]>0])
    dst=OUT/'memory.json'
    if args.save:
        with dst.open('x') as f:
            json.dump(result,f,indent=1,allow_nan=False)
            f.write('\n')
    else:
        assert json.loads(dst.read_bytes())==result
