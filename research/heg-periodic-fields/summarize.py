"""Recreate the tables from stored comparison summaries without sampling."""
from forecast import *
import json
def read(name):
    with open("results/"+name+".json") as f:
        return json.load(f)
def show(a,b):
    return f"{a:.2f} ± {b:.2f}"
def pair(a):
    return show(a["gain"][0],a["se"][0])
lines=[]
def emit(s=""):
    lines.append(s)
emit("# Energy comparisons")
emit()
emit("All figures are µHa per electron with estimated one-standard-error sampling uncertainty. Positive gains lower the energy. No row cleared the frozen uniform compression condition. See the [diagnostics](README.md#compression-and-sampling) before using any result.")
for name,items in [("Frozen transfers",test),("Development cells evaluated on fresh chains",train)]:
    emit()
    emit("## "+name)
    emit()
    emit("| N, radius | Gain vs Grok | Gain vs base | Direct new energy | Reweighted new energy | Weight ESS fraction | Uniform max B | Equilibrium max B |")
    emit("|---|---:|---:|---:|---:|---:|---:|---:|")
    for item in items:
        a,b=read(item),read(item+'_direct')
        eq=max(q['max'][1] for q in b['equilibrium'].values())
        emit(f"| [{item.replace('_',', ')}](results/{item}.json) | {pair(a)} | {show(a['gain'][1],a['se'][1])} | [{show(*b['energy'])}](results/{item}_direct.json) | {show(a['energy'][2],a['energy_se'][2])} | {a['weights_ess'][2]:.3f} | {a['compression_max']:.2f} | {eq:.2f} |")
emit()
emit("## Fitted 3D spectral addition")
emit()
emit("The last fit uses separate coordinates and local energies at each radius. The estimated total adds two paired gains from independent sampling streams with standard errors combined in quadrature, conditional on the chosen models. Direct energies use a third stream. Each combined trial failed the uniform compression condition.")
emit()
emit("| Radius | Gain vs field | Total gain vs Grok | Direct combined energy | Reweighted combined energy | Uniform max B | Equilibrium max B |")
emit("|---|---:|---:|---:|---:|---:|---:|")
for r in (30,40,60,70,80,90):
    a,b=read(f'14_{r}'),read(f'combined{r}')
    total=show(a['gain'][0]+b['gain'][0],np.hypot(a['se'][0],b['se'][0]))
    emit(f"| [{r}](results/combined{r}.json) | {pair(b)} | {total} | {show(*b['direct'])} | {show(b['energy'][2],b['energy_se'][2])} | {max(b['random'].values()):.2f} | {max(b['equilibrium'].values()):.2f} |")
emit()
emit("## Projection from 26 electrons in 2D to 14 in 3D")
emit()
emit("| Radius | Raw gain vs base | Projected gain vs base | Projected gain vs Grok | Predicted scale | Fitted scale | Uniform max B | Equilibrium max B |")
emit("|---|---:|---:|---:|---:|---:|---:|---:|")
for r in [40,70,90]:
    a=read(f'bridge{r}')
    raw=a['all_energy'][0]-a['all_energy'][a['labels'].index('raw')]
    emit(f"| [{r}](results/bridge{r}.json) | {raw:.2f} | {show(a['gain'][1],a['se'][1])} | {pair(a)} | {.5*(r/30)**1.2:.3f} | {a['optimum']:.3f} | {max(v['max'][1] for v in a['random'].values()):.2f} | {max(v['max'][1] for v in a['equilibrium'].values()):.2f} |")
emit()
emit("## Short target refits after a loss")
emit()
emit("The selected four 2D cases each used 12,288 labeled training frames, followed by 32,768 new comparison frames. [Diagnostics](results/recovery.json)")
emit()
emit("| N, radius | Gain vs Grok | Gain vs first transfer |")
emit("|---|---:|---:|")
for item,a in read('recovery').items():
    emit(f"| {item.replace('_',', ')} | {pair(a)} | {show(a['all_energy'][3]-a['energy'][2],a['controls_vs_primary_se'][3])} |")
open('RESULTS.md','w').write('\n'.join(lines)+'\n')
