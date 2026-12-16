# SPDX-License-Identifier: Apache-2.0
"""Paired energy changes and the strength scan."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
here=Path(__file__).resolve().parent
dev,hold=[json.loads((here/f'balance/{name}.json').read_text())['total'] for name in ['summary','confirmation']]
ink,blue,teal,ochre='#162d42','#45679e','#00776c','#ac5128'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#becbd3','axes.titleweight':'bold'})
fig,(a,b)=plt.subplots(1,2,figsize=(13.8,5.7),gridspec_kw={'width_ratios':[1,1.1]})
fig.subplots_adjust(left=.155,right=.97,bottom=.24,top=.73,wspace=.31)
fig.text(.037,.9,'How much does the displacement matter?',fontsize=21,weight='bold')
fig.text(.038,.824,'Square cell  /  26 electrons  /  rₛ = 50       •       Paired energy changes in µHa per electron       •       Lower is better',fontsize=11)
a.set_title('Separate sampling runs',loc='left',pad=13)
b.set_title('Strength of the projected field',loc='left',pad=13)
labels=['Coulomb 5 − compact','Coulomb 8 − compact','Coulomb 8 − Coulomb 5','Projected − compact','Projected − Coulomb 8']
names=['wide5-base','wide8-base','wide8-wide5','c175t0-base','c175t0-wide8']
a.set_yticks(np.arange(5),labels)
a.axvline(0,color='#919fab',lw=1)
for data,col,label,offset in [(dev,blue,'First four runs',-.115),(hold,teal,'Two new runs',.115)]:
    m,se=np.array([data[n]['pooled'] for n in names]).T
    a.errorbar(m,np.arange(5)+offset,xerr=se,fmt='o',color=col,capsize=3,label=label)
a.set_ylim(4.6,-.6)
a.grid(axis='x',alpha=.15)
a.legend(loc='upper left',bbox_to_anchor=(-.04,-.115),ncol=2,frameon=False)
b.axhline(0,color='#919fab',lw=1)
b.set_ylabel('Change from Coulomb 5')
for t,label,col,off in [(0,'No trace term',blue,-.019),(10,'Full trace term',ochre,.019)]:
    c=np.array([50,100,150,175,200])
    m,se=np.array([dev[f'c{i}t{t}-wide5']['pooled'] for i in c]).T
    b.errorbar(c/100+off,m,yerr=se,fmt='o-',color=col,capsize=3,lw=1.4,label=label)
b.set_xticks(c/100,['0.5×','1×','1.5×','1.75×','2×'])
b.legend(loc='upper left',bbox_to_anchor=(-.04,-.115),ncol=2,frameon=False)
b.grid(axis='y',alpha=.15)
fig.text(.038,.039,'Bars show one estimated standard error. Projected uses 1.75× strength. The strength scan uses the first four runs only.',fontsize=10)
fig.savefig(here/'balance.png',dpi=145)
