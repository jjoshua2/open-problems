"""Make the numerical appendix from the small saved results only."""
from pathlib import Path
import json
from statistics import median
import math
path=Path('spectra/data')
def read(k):return json.loads((path/(k+'.json')).read_text())
def pm(v,p=3):return f'{v[0]:.{p}f} ± {v[1]:.{p}f}'
def table(s):
    rows.extend(['','| '+' | '.join(s.split(','))+' |','|'+ '---|'*(s.count(',')+1)])
def add(*v):rows.append('| '+' | '.join(map(str,v))+' |')
rows=['# Numerical appendix','','Differences in µHa per electron use positive savings. Each reference state is identified in the [methods](README.md). Errors are one chain-based SE at fixed parameters. Percentages in the reweighting columns measure weight concentration before serial correlation.','', '## Direct samples','','The last three columns are signed standard-error units. Bold marks absolute values above two.']
table('State,Chains × saves,Energy,Local SD,Start,Time,Kinetic')
def check(a):return ('**%.2f**' if abs(a)>2 else '%.2f')%a
for tag in ['P25S74','P25S114','P25S114repeat','extendedS74','extendedS114','combo0','combo1','refB90','DsoftB90','DsoftB90repeat','testB75','testB100','testF34','testS40']:
    d=read(tag);a=d['stats']
    add(f'[{tag}](data/{tag}.json)',' × '.join(map(str,d['spec'][:2])),pm(a['E'],2),round(a['std'],1),check(a['groups']),check(a['time']),check(a['balance'][0]/a['balance'][1]))
rows+=['','## Positive amplitude ratios','','Extended models use the g state as reference, P25 also uses g, and Dsoft uses the combined Gaussian and additional backflow. Repeats share the forward calculation.']
table('State,Forward,Reverse,Equal mean,Forward ESS,Reverse ESS')
for tag in ['P25S74','P25S114','P25S114repeat','DsoftB90','DsoftB90repeat','extendedS74','extendedS114']:
    if tag.startswith('ext'):
        ref='extcheck'+tag[8:];a=read('pair'+tag[8:])['results']['all']['both']
    else:ref='verify'+tag;a=read(ref)['forward']
    b=read(ref)['reverse'];x,u=a['gain'];y,v=b['gain']
    add(f'[{tag}](data/{ref}.json)',pm(a['gain']),pm(b['gain']),pm([(x+y)/2,math.hypot(u,v)/2]),'%.1f%%'%(100*a['ess']),'%.1f%%'%(100*b['ess']))
rows+=['','## Spectral shrinkage on each stored update','','Each line starts from the original trajectory. GS is one pass with the same curvature. The rightmost column uses the smaller of the pre- and post-shrinkage step limits, on the four selected fluid trajectories.']
table('State step,ρ,Joint,GS,Difference only,Shrunk,Shrunk minus joint,Cap first')
diff=[]
for id in ['F30','F32','C30','C32','S74','S114','B90','X90']:
    for j in range(3):
        key=id+str(j);a=read('svd'+key);m=a['models'];d=m['shrink']['vsjoint'];diff.append(d[0])
        capped=pm(read('cap'+key)['gain'],2) if id in ['F30','F32','S74','B90'] else '—'
        add(f'[{id} {j+1}](data/svd{key}.json)',round(a['info']['s'][0]**2,3),*(pm(m[k]['gain'],2) for k in ['joint','gs','diffOnly','shrink']),pm(d,2),capped)
rows+=['',f'Shrinkage won {sum(v>0 for v in diff)} of {len(diff)} point comparisons. Median difference {median(diff):+.3f} µHa/e. The updates share training history. These counts are descriptive.','','## Width-one Gaussian transfer','','Both dimension-specific source vectors are shown with split scaling. Geometry uses the target metric with the prespecified coefficient. The fitted column uses training energies.']
table('Cell,Scalar forecast,Scalar fitted,From 74,From 54,Geometry,Fitted')
for id in ('S74','S114','F32','F34','S40','B75','B90','B100'):
    z=read('transport'+id);w=z['models']
    add(f'[{id}](data/transport{id}.json)',round(z['formula'],3),round(z['estimate'],3),*(pm(w[k]['gain'],2) for k in ('S74split','B90split','geometry','own')))
rows+=['','## Spin observables at N = 120','','The last three columns give the largest absolute split statistic across real and imaginary spin components, the same for charge, and both tests of charge Bragg strength.']
table('Sample,Spin real,Spin imaginary,Spin splits,Charge splits,Bragg splits')
for p in sorted(path.glob('sp[0-9]*.json')):
    z=read(p.stem)
    def flag(keys):return check(max(abs(z[k][j]) for k in keys for j in ['start','time']))
    add(f'[{p.stem}](data/{p.name})',pm(z['spinRe']['value'],5),pm(z['spinIm']['value'],5),flag(['spinRe','spinIm']),flag(['chargeRe','chargeIm']),flag(['bragg']))
Path('spectra/results.md').write_text('\n'.join(rows)+'\n')
