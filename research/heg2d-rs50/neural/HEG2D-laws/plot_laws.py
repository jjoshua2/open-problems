# SPDX-License-Identifier: Apache-2.0
"""Matched and unmatched energy questions on the same ensembles."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
here=Path(__file__).resolve().parent
data=json.loads((here/'laws/summary.json').read_text())
ink,blue,teal,ochre='#192e41','#406195','#087369','#aa5223'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#becbd3','axes.titleweight':'bold'})
fig,axes=plt.subplots(1,2,figsize=(12.5,5.6))
fig.subplots_adjust(left=.075,right=.98,bottom=.225,top=.73,wspace=.23)
fig.text(.035,.90,'What the Coulomb replacement changes',fontsize=21,weight='bold')
fig.text(.036,.82,'26 electrons   /   rₛ = 50      •      Paired energy changes in µHa per electron      •      Lower is better',fontsize=12)
a,b=axes
a.set_title('Coulomb minus fitted pair at the same depth',loc='left',pad=12)
b.set_title('Each model versus the old five-step state',loc='left',pad=12)
steps=[5,6,7,8,9,10,12]
def draw(ax,key,model,offset,color,label):
    z=data[key]['total']
    m,se=np.array([z[model(n)]['pooled'] if model(n) in z else [0.,0.] for n in steps]).T
    ax.errorbar(np.array(steps)+offset,m,yerr=se,lw=1.6,color=color,fmt='o-',capsize=3,ms=5,label=label)
for ax in axes:
    ax.axhline(0,color=ink,lw=.9)
    ax.grid(axis='y',color='#e3e9ec')
    ax.set_axisbelow(True)
    ax.set_xticks(steps)
    ax.set_xlabel('Number of additional steps',labelpad=7)
    ax.margins(x=.07)
draw(a,'development',lambda n:f'wide{n}-repeat{n}',-.08,blue,'Archived compact draws')
draw(a,'fresh',lambda n:f'wide{n}-repeat{n}',.08,teal,'New direct and mixture draws')
draw(b,'fresh',lambda n:f'repeat{n}',-.08,ochre,'Fitted pair')
draw(b,'fresh',lambda n:f'wide{n}',.08,teal,'Coulomb')
a.legend(frameon=False,loc='lower left')
b.legend(frameon=False,loc='upper left')
fig.text(.038,.059,'Bars show ±1 estimated standard error. The right panel uses fresh draws only. Estimates share samples, and overlap falls at longer paths.',fontsize=10,color='#445b6b')
fig.savefig(here/'comparison.png',dpi=155)
