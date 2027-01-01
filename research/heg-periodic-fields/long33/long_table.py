# SPDX-License-Identifier: Apache-2.0
"""Attempt inventory for the longer propagation tests."""
from verify_long import *
def make():
    report=['# Change of propagation and run length','',
        'E, B and price gains are µHa/e. G labels the fluid and C the crystal. E is the ordinary signed local energy. [Results](long.json) · [Trial specification](plan.md). Tests are excluded throughout.','',
        '## Interrupted jobs','',
        '| Attempt | Motion / shift | Burn | Requested / propagated | Result |',
        '|---|---|---|---|---|',
        '| [Original 1 C11 test](failed-control.json) | 95680111 / 95980111 | 128 | 256 / 256 | No estimate. Three failed uniform denominators. [Trace](failure.txt) |',
        '| [Reproduction](diagnose.py) | Same | 128 | 256 / 256 | Same failure, signs match. No estimate |',
        '| [Interrupted 1 G11](interruption.txt) | 94680101 | 8192 | 65536 / 65536 | Diagnostic sign error before archive. No estimate. Same seed replay below |','',
        'The first four extended tests and first C11 are listed once. [Initial files](first.sha256) · [restored bank and cards](preserved.sha256). All files in the hashes match.','']
    cards=[]
    details=[]
    controls=[]
    history=[]
    for j in (1,2):
        d=HERE/f'batch{j}'
        for test in (True,False):
            for p,t in COMBOS:
                k=key(p,t)+('test' if test else '')
                r=read(d/(k+'.json'))
                c=r['cfg']
                tag=f"[{j} {p}{10+t}{' check' if test else ''}](batch{j}/{k}.json)"
                m=c['count']*8
                z=r['stats']
                e=z['E']
                pts=r['points']
                warnings=names(r)
                if pts and not all(v['passed'] for v in pts['tests']):
                    warnings+=' + stencil'
                cards.append([tag,c['seed'],c['shift'] or '—',c['burn'],f'{m}/{m}',
                              'excluded' if test else pair(e['value']),'—' if test else pair(z['gainPrice']['value'],4),
                              warnings,round(r['seconds'],1)])
                if test: continue
                a=read(d/(k+'blocks.json'))
                w=r['weights']['E']
                acc=np.array(r['info']['accept']).mean(1)
                details.append([tag,round(e['influenceVariance'],1),round(e['tau'],2),round(m/e['tau']/r['seconds'],1),
                    round(w['ESS'],4),round(w['sign'],5),round(w['maxRelative']/m,6),round(max(a['squared']),4),
                    round(max(a['rhat']),5),max(r['motion']['longestHolds']),'/'.join(f'{x:.3f}' for x in acc)])
                h=drift(a)
                controls.append([tag,pair(e['start']),round(h['start'][2,0],3),pair(e['time']),pair(h['uniformTime'][:,0]),
                                 pair(h['orderedTime'][:,0]),pair(z['B']['value'],2),pair(z['B']['time'],2),
                                 pair(z['gain']['value'],4)])
                if p=='C':
                    history.append([tag]+['%.4f'%min(row['order'][::2]) for row in r['info']['checkpoints']])
    report+=table(['Job','Seed','Shift','Burn','Requested / retained','E','Price gain','Warnings','s'],cards)
    report+=['## Efficiency and sign','',
        'Variance uses energy influence. Time is integrated autocorrelation in cycles. ESS/s includes controls within each production card. Fraction refers to signed weight ESS before temporal dependence. Share is the largest fraction of squared influence among all twelve diagnostics. R-hat uses split signed influences.','']
    report+=table(['Job','Variance','Time','ESS/s','Fraction','Sign','Max weight','Share','R-hat','Hold','HMC/plain'],details)
    report+=table(['Job','E start','Start 512 SE','E time','Uniform time','Ordered time','B','B time','Raw gain'],controls)
    report+=['## Minimum instantaneous Bragg power over uniform crystal chains','',
             'Checkpoints count from the end of the 96 initialization moves. These are instantaneous powers. No frame was discarded based on order.','']
    report+=table(['Job',0,1,4,16,64,256,512,4096,8192,12288],history)
    r=read(HERE/'long.json')['results']
    report+=['## Equal weights for the longer runs','',
             'Gap means fluid minus crystal. Diff means 11 minus 10. Block errors are the maximum across all common widths. Start is uniform minus ordered, time is early minus late.','']
    z=[]
    for k in ('G10','G11','C10','C11','Gboth','Cboth','gap10','gap11','gapboth','Gdiff','Cdiff','gapdiff'):
        a=r[k]
        q=a['mean']
        z.append([k,pair(q['E']),round(a['errors']['E']['maxSE'],3),pair(a['start']['E']),pair(a['time']['E']),
                  pair(q['B'],2),pair(q['gain'],4),pair(q['gainPrice'],4),round(a['errors']['gainPrice']['maxSE'],4)])
    report+=table(['Trial','E','Block','Start','Time','B','Raw gain','Price gain','Block'],z)
    return '\n'.join(report).strip()+'\n'
if __name__=='__main__':
    p=HERE/'tables.md'
    src=make()
    if sys.argv[1:]==['--save']:
        with p.open('x') as f: f.write(src)
    else:
        assert p.read_text()==src
