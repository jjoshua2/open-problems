# SPDX-License-Identifier: Apache-2.0
"""Figure from the frozen summary and relaxed site positions."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path('order')
d=json.loads((root/'summary.json').read_text())
c='#10314a';a='#007d78';b='#bb4c28'
plt.rcParams.update({'font.size':11,'text.color':c,'axes.labelcolor':c,'xtick.color':c,'ytick.color':c,
                     'axes.edgecolor':'#b4c7ce','axes.titleweight':'bold','font.family':'DejaVu Sans'})
fig,ax=plt.subplots(1,3,figsize=(15.3,5.3),gridspec_kw=dict(width_ratios=[1,1.05,1.04]))
fig.subplots_adjust(left=.04,right=.98,bottom=.21,top=.77,wspace=.49)
fig.text(.04,.91,'26 electrons in a square cell',fontsize=21,weight='bold')
fig.text(.04,.842,'Classical relaxation, quantum order and a second independent backflow layer    /    rₛ = 50    /    Γ    /    13 ↑  13 ↓',fontsize=12)
X=np.load(root/'relax.npz')['x'][64]
Q=np.array([[3,-4],[5,2]])
U=np.rint(X@Q.T)@np.linalg.inv(Q.T)
assert len(np.unique(np.round(U%1,5),axis=0))>=26
Y=X-U
assert np.max(abs(Y))<.08
u=(U+.07)%1
v=u+Y
p=ax[0];p.set_aspect('equal')
p.set_title('A    The lattice shears',loc='left',pad=14)
p.scatter(*u.T,s=48,lw=1.2,edgecolor=b,facecolor='white',label='Oblique',zorder=2)
p.quiver(*u.T,*Y.T,angles='xy',scale_units='xy',scale=1,width=.004,color=c)
p.scatter(*v.T,s=23,color=a,label='Relaxed',zorder=3)
p.set(xlim=(-.025,1.025),ylim=(-.025,1.025),xticks=[],yticks=[])
p.legend(ncol=2,frameon=False,bbox_to_anchor=(.5,-.05),loc='upper center',handletextpad=.35)
p=ax[1];p.set_title('B    Local order',loc='left',pad=14)
rows=[d['allstructure']['peaks']['max']]+[d['crystals'][s]['peaks']['max'] for s in ['644814','644815','644813']]
x,e=np.array(rows).T
p.barh(range(4),x,color=[a,'#a8becb','#769aaa',c],height=.56)
p.errorbar(x,range(4),xerr=e,ls='',color=c,capsize=4)
for i,t in enumerate(x):p.text(t+.22,i,f'{t:.2f}',va='center')
p.set(yticks=range(4),yticklabels=['Compact','Square','Relaxed','Oblique'],xlim=(0,5.8),xlabel='Strongest oblique star per sample')
p.invert_yaxis()
p=ax[2];p.set_title('C    Energy change',loc='left',pad=14)
r=[x['results']['next_compact']['value'] for x in [*d['direct'].values(),*d['validation'].values()]]+[d['combined']['next_compact']['pooled']]
p.axvline(0,c='#7c9199',ls='--',lw=1.3)
for i,(t,e) in enumerate(r):
    p.errorbar(t,i,xerr=e,capsize=4,fmt='o' if i<6 else 'D',color=c if i<4 else b if i<6 else a,lw=2)
p.axhline(5.5,c='#b4c7ce',lw=1)
p.set(yticks=range(7),yticklabels=[*d['direct'],*d['validation'],'Pooled'],xlabel='Layer − compact   (µHa / electron)')
p.invert_yaxis()
for p in ax[1:]:
    p.set_axisbelow(True);p.grid(axis='x',alpha=.2)
    p.spines[['top','right','left']].set_visible(False);p.tick_params(axis='y',length=0)
fig.text(.04,.045,'A   Displacements at true scale.      B   Crystals sampled before translation projection.      C   Orange runs doubled warm-up. Error bars show one estimated SE.',fontsize=10)
fig.savefig('comparison.png',dpi=160)
