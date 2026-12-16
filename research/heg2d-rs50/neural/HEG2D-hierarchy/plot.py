# SPDX-License-Identifier: Apache-2.0
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,'text.color':'#172d47',
                     'axes.labelcolor':'#172d47','ytick.color':'#45596c','xtick.color':'#45596c'})
colors=['#bf4827','#007a75']
fig,axs=plt.subplots(1,2,figsize=(11.2,4.6),gridspec_kw={'width_ratios':[1.15,1]})
fig.subplots_adjust(left=.085,right=.967,top=.76,bottom=.18,wspace=.44)
fig.text(.03,.914,'Does the starting configuration change the result?',fontsize=17,weight='bold')
fig.text(.03,.843,'26 electrons at rₛ = 50    /    Neural backflow    /    8 chains per group',fontsize=11)
records=json.load(open('escape.json'))
t=100*np.arange(1,25)
ax=axs[0]
for j,name in enumerate(('Original','Capped')):
    v=np.asarray([q['mode'] for q in records]).reshape(-1,4,8)[:,2*j+1,:]
    ax.fill_between(t,v.min(1),v.max(1),color=colors[j],alpha=.16,linewidth=0)
    ax.plot(t,v.mean(1),c=colors[j],lw=2.6,label=name)
ax.set_yscale('log')
ax.set_ylabel('Lowest-mode density power')
ax.set_ylim(1.e-5,2)
ax.set_xticks([100,800,1600,2400])
ax.set_xlabel('Metropolis proposals')
ax.set_title('Compressed starts',loc='left',fontsize=12,weight='bold')
ax.legend(frameon=False,loc='center right')
ax=axs[1]
z=np.asarray([q['log'] for q in records]).reshape(-1,4,8)[-8:].mean(0)
for i,row in enumerate(z):
    ax.scatter(row,i+np.linspace(-.17,.17,8),color=colors[i//2],s=16)
    ax.text(row.max()+39,i,f'{row.mean():,.0f}',va='center',fontsize=10)
ax.set_xlim(0,1450)
ax.set_yticks(range(4),['Original · spread','Original · compressed','Capped · spread','Capped · compressed'])
ax.set_ylim(3.55,-.55)
ax.set_xlabel('Mean log |Ψ| per chain')
ax.set_title('Last 800 proposals',loc='left',fontsize=12,weight='bold')
for a in axs:
    a.grid(True,color='#e7eaed')
    a.set_axisbelow(True)
    a.tick_params(length=0,pad=5)
fig.text(.03,.028,'Shading shows the range across chains. Each dot averages eight snapshots. Both implementations use the same additive constant.',fontsize=9)
fig.savefig('escape.png',dpi=155)
