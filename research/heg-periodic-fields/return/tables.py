from pathlib import Path
import json
r=Path('return')
def read(name):return json.loads((r/'data'/(name+'.json')).read_text())
def key(k):return tuple(map(int,k.split('_')))
def cell(k):return k.replace('_',' / ')
def fmt(x):return f"{x[0]:.2f} ± {x[1]:.2f}"
def value(d,a,b):
    if b not in d['labels']:return '—'
    v=d['by_trial'][a][b]
    i,j=[d['labels'].index(k) for k in (a,b)]
    good=(min(d['weights_ess'][i],d['weights_ess'][j])>=.15 and
          max(d['max_chain'][i],d['max_chain'][j])<=.1 and max(d['rhat'])<=1.05 and
          max(abs(v['start_z']),abs(v['time_z']))<=3.5)
    return fmt([v['gain'],v['se']])+('' if good else ' †')
lines=['# Paired savings and independent energies','',
       'All energies are in µHa/e. A positive A vs B entry means A is lower. Errors are one chain-based standard error conditional on the fitted states. † marks a failed weight, split or R-hat check on the indicated comparison. Compression is reported separately. The same seed numbers across cells preclude treating the rows as independent replicates.','']
def head(label,fields):
    lines.extend(['## '+label,'',' | '.join(fields.split(',')),' | '.join(['---']+['---:']*fields.count(','))])
def row(*args):lines.append(' | '.join(map(str,args)))
def end():lines.append('')
a=read('confirmation')
head('Frozen small 2D test','N / rs,3D vs pairs,3D vs Grok,Free vs Grok,Free vs prior field,Free vs short refit,3D weight ESS,Fails / 64')
for k,d in a.items():
    row(cell(k),value(d,'pairs3d','pairs'),value(d,'pairs3d','grok'),*[value(d,'all',j) for j in ['grok','field','refit']],f"{d['weights_ess'][2]:.3f}",d['uniform']['0.85']['pos'][2])
end()
a=read('ctrl')
head('Matched controls on the reduced small test and full large test','N / rs,3D vs pairs,3D vs 2D,3D vs one width,Both vs 2D,Free vs 3D')
for k in sorted(a,key=key):
    d=a[k]
    row(cell(k),*[value(d,'pairs3d',q) for q in ['pairs','pairs2d','onewidth']],value(d,'both','pairs2d'),value(d,'all','pairs3d'))
end()
a=read('geometry')
head('2D sixth vs second order without Grok angular terms','N / rs,Pair only,With vectors,With vectors and tensors')
for k in sorted(a,key=key):
    row(cell(k),*[value(a[k],q+'6',q+'2') for q in ['pair','vec','all']])
end()
a=read('back');b=read('direct3')
head('14-electron 3D return','rs,New vs previous combined,New vs second order,Reverse vs previous combined,Direct energy,Reverse ESS,Max uniform B')
for k in sorted(a,key=int):
    d=b[k]
    row(k,value(a[k],'sixth_plus','combined'),value(a[k],'sixth_plus','second_plus'),fmt([d['gain'][0],d['se'][0]]),fmt([d['energy'][0],d['energy_se'][0]]),f"{d['weights_ess'][1]:.3f}",round(max(d['uniform'].values()),1))
end()
a=read('shells');b=read('joint')
head('Eight-shell 2D development comparisons and independent direct samples','N / rs,Joint vs base,Joint vs local,Scale vs local,Local vs vector,Joint reweighted E,Joint direct E,Max R-hat,Max uniform B')
for k in sorted(a,key=key):
    d=a[k]
    if k not in b:continue
    q=b[k]
    row(cell(k),value(d,'joint','base'),value(d,'joint','local'),value(d,'scale','local'),value(read('ctrl')[k],'all','vec'),round(d['all_energy'][3],2),fmt(q['energy']),round(max(q['rhat']),3),round(max(q['random'].values()),1))
end()
a=read('slope')
head('Fresh paired test of the wavelength prediction','N / rs,Joint vs local,Scale vs local,Slope vs local,Affine vs local,Joint vs slope,Joint vs affine,α,Slope share')
for k in sorted(a,key=key):
    d=a[k]
    row(cell(k),*[value(d,q,'local') for q in ['joint','scale','slope','affine']],value(d,'joint','slope'),value(d,'joint','affine'),round(d['alpha'],3),f"{d['by_trial']['slope']['local']['gain']/d['by_trial']['joint']['local']['gain']:.0%}")
end()
a=read('transfer')
head('Savings from fitting the full joint correction instead of transferring amplitudes','From → to (N / rs),Fixed,One fitted,Two fitted,Four fitted')
for k,d in a.items():row(cell(k.replace('_to_',' → ')),*[value(d,'target',q) for q in ['fixed','one','two','four']])
end()
lines.append('All four transfers re-center using the training mean on the destination. The donor keeps the same shell indices and the same real-space widths in spacing units. The density comparison changes both the Hamiltonian and the underlying SJB. The exponent applies to the added bounded layer only.')
(r/'TABLES.md').write_text('\n'.join(lines)+'\n')
