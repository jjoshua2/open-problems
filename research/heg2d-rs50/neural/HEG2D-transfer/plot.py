# SPDX-License-Identifier: Apache-2.0
from common import *
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
rows=json.loads((root/'results.json').read_text())
fresh=json.loads((root/'replication.json').read_text())
ink,blue,teal,amber='#142e43','#476999','#04776b','#b35924'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#becbd3','axes.titleweight':'bold'})
fig,(a,b)=plt.subplots(1,2,figsize=(13.9,5.9))
fig.subplots_adjust(left=.14,bottom=.25,right=.975,top=.735,wspace=.40)
fig.text(.045,.899,'Can one correction transfer across electron gases?',fontsize=21,weight='bold')
fig.text(.046,.817,'Energy saved relative to each baseline   /   µHa per electron   /   right of zero favors the correction',fontsize=12)
def draw(ax,data,key,ids,offset,color,label):
    values=np.array([[-data[s][key]['delta'],data[s][key]['se']] for s in ids])
    ax.errorbar(values[:,0],np.arange(len(ids))+offset,xerr=values[:,1],fmt='o',color=color,label=label,capsize=3,lw=1.6)
def setup(ax,title,labels):
    ax.set_title(title,loc='left',pad=12)
    ax.axvline(0,color='#91a2b4',lw=1)
    ax.grid(axis='x',alpha=.15)
    ax.set_ylim(len(labels)-.5,-.5)
    ax.set_yticks(np.arange(len(labels)),labels)
    ax.tick_params(axis='y',length=0,pad=8)
    ax.legend(loc='upper left',bbox_to_anchor=(-.05,-.115),frameon=False,ncol=2,columnspacing=1.2)
draw(a,rows,'box1_old',sum(groups,[]),-.125,amber,'Fixed box range')
draw(a,rows,'local1_old',sum(groups,[]),.125,teal,'Fixed range in rₛ')
setup(a,'Same coefficients, different units',['42   /   rₛ 50','58   /   rₛ 50','74   /   rₛ 50','21 ↑  /   rₛ 75','37 ↑  /   rₛ 40','37 ↑  /   rₛ 75'])
new=[order[i] for i in [4,5,0,3]]
draw(b,fresh,'fixed',new,-.115,teal,'Fixed 26-electron rule')
draw(b,fresh,'two',new,.115,blue,'Two-system fit')
setup(b,'Fresh chains with the scaled range',['74 held out','37 ↑ held out¹','42¹','37 ↑  /  rₛ 40'])
fig.text(.045,.061,'Bars show one estimated standard error.  ↑ Fully polarized.  ¹ The fresh runs use the neural Jastrow baseline here.',fontsize=10)
fig.text(.045,.022,'Every system has its own previously trained baseline. Only the added layer transfers. The box-range estimate for 74 has poor weight overlap.',fontsize=10)
fig.savefig('transfer.png',dpi=155)
