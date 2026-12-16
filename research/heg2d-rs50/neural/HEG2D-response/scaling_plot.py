# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows=json.loads(Path('size.json').read_text())
pred=json.loads(Path('scaling.json').read_text())
fig,ax=plt.subplots(figsize=(10.3,4.6))
fig.subplots_adjust(left=.09,right=.97,top=.72,bottom=.22)
fig.text(.036,.91,'How well does one density rule travel across sizes?',size=16,weight='bold',color='#172f46')
fig.text(.036,.84,'Motion–amplitude interaction relative to the rounded prediction, 4 to 8 steps',size=11,color='#45556a')
rs=[5,10,20,30,40,50]
ax.axhline(1,lw=1.4,color='#244358')
ax.axvspan(-.42,.42,color='#eaf4f6',zorder=-5)
for i,(label,color,m) in enumerate(zip(['21','26','37','42','Neural 26'],['#1452a0','#267546','#b55016','#7a449c','#162c44'],['o','s','^','D','*'])):
    x,y,e=[],[],[]
    for j,r in enumerate(rs):
        key=f'n{r}_1.0' if i==4 else f'{label}_P_{label}_0_{r}' if i in [0,2] else f'{label}_P_{int(label)//2}_{int(label)//2}_{r}'
        if key not in rows:continue
        a,b=np.array(rows[key]['interaction'])/pred[str(r)]['rounded']
        x.append(j+(i-2)*.105)
        y.append(a)
        e.append(b)
    ax.errorbar(x,y,yerr=e,color=color,fmt=m,capsize=3,lw=1.5,ms=10 if i==4 else 6,label=label)
ax.set(xticks=range(6),xticklabels=[str(v) for v in rs],ylim=(.85,1.17),xlim=(-.48,5.5),yticks=[.9,.95,1.,1.05,1.1,1.15],yticklabels=['90%','95%','100%','105%','110%','115%'],xlabel='Density parameter  $r_s$')
ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,1.24),ncol=5,fontsize=10)
ax.spines[:].set_visible(False)
ax.grid(axis='y',color='#e2e7eb',zorder=-2)
ax.set_axisbelow(True)
ax.tick_params(length=0,pad=6,colors='#314352')
fig.text(.036,.035,'Bars show one estimated standard error. Shading marks the extrapolation at 5. Neural points use the full capped term.',fontsize=9,color='#45556a')
fig.savefig('scaling.png',dpi=155)
