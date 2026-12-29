"""Regenerate all research estimates, including failed screens, from the draw arrays."""
import csv,json
from pathlib import Path
import numpy as np
from analyze import row,decide,contrast


def write(name,obj):
    Path(name).write_text(json.dumps(obj,indent=2,allow_nan=False,default=lambda x:x.item())+'\n')


def main():
    ref={r['instance_id']:r for r in csv.DictReader(open('baseline.csv'))}
    root=Path("out")
    pilot={p.stem:row(p)[0] for p in sorted(root.glob('p-*.npz'))}
    assert len(pilot)==16,len(pilot)
    write("pilots.json",pilot)
    summary={}
    for left in sorted(root.glob('c-*-70219.npz')):
        right=str(left).replace('70219','80341')
        r=decide((left,right),ref)
        name=r['runs'][0]['model']
        summary[name]=r
        if name in ('Heisenberg/pyrochlore-2x2x4_64_P','Heisenberg/shuriken_96_P'):
            direct,_=row(root/f"direct{r['runs'][0]['n']}.npz")
            for k in ('sha256','scale','quadratic'):
                assert r['runs'][0]['info'][k]==direct['info'][k]
            r['direct']=direct
            r['direct_z']=contrast(direct['all'],r['all'])
    assert len(summary)==4
    write('confirmation.json',summary)
    reports=['# All transfer screens','',
        'Each point uses seed 121 and all 4,096 draws. Errors are the maximum of chain, blocking and autocorrelation estimates. These screens selected candidates only.','',
        '| Model | Checkpoint | Listed¹ | Indexed | Screen | Hill √n / 1% |',
        '|---|---|---:|---:|---:|---:|']
    def hill(a):
        return ' / '.join(f'{i:.2f}' for i in a['hill'])
    def fmt(a):
        return f"{a['mean']:.8f} ± {a['sigma']:.8f}"
    for r in sorted(pilot.values(),key=lambda r:r['model']):
        name=r['model']
        a=r['all']
        b=ref[name]
        reports.append(f"| {name} | {Path(r['info']['state']).stem} | {float(b['listed_energy']):.6f} | {b['our_energy'] or '—'} | {fmt(a)} | {hill(a)} |")
    reports.extend(['','¹ Listed values use the December 28 research-index progress snapshot. For J1J2/square_144_P_0.6 the verifier instance selects −0.4784. The pilot misses both targets.','','## New independent seeds','',
        '| Cell | Energy/site | SE below prior² | Pooled Hill by seed | Lowest start fit | Failed checks |',
        '|---|---:|---:|---:|---:|---|'])
    for k,r in summary.items():
        a,b=r['runs']
        failed=', '.join(r['issues']) or 'None'
        reports.append(f"| {k} | {fmt(r['all'])} | {r['prior_z']:.2f} | {hill(a['all'])}, {hill(b['all'])} | {r['min_group_hill']:.2f} | {failed} |")
    reports.extend(['','² Signed difference divided by quadrature SE using published sampling errors. This comparison cannot account for the systematic uncertainty of the older short warm-ups. The prespecified record rule also requires >3 combined SE against the prior. Start-group Hill fits were reported separately.',''])
    Path('TABLES.md').write_text('\n'.join(reports))
    if (root/'valid-681037.npz').exists():
        write('square196.json',decide([root/f'valid-{s}.npz' for s in (395041,681037)],ref))


if __name__=='__main__':
    main()
