# SPDX-License-Identifier: Apache-2.0
"""Plot paired energy reductions with one standard error."""
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
d=json.loads(Path('results.json').read_text())
rows={k:r for x in d['folds'].values() for k,r in x['runs'].items()}
ids=['648221','648222','fresh37_P_37_0_40','fresh37_P_37_0_75','fresh42_P_21_21_50']
labels=['26  ·  50    A','26  ·  50    B','37  ·  40','37  ·  75','42  ·  50']
fig,aa=plt.subplots(1,3,figsize=(12,4.9))
fig.subplots_adjust(left=.148,right=.97,top=.69,bottom=.23,wspace=.36)
ink='#132e44'
muted='#496377'
fig.text(.034,.89,'When do more electron correlations help?',fontsize=19,weight='bold',color=ink)
fig.text(.035,.812,'Energy saved per electron (µHa)   /   Points to the right of zero favor the added term. Bars show one standard error.',fontsize=11,color=muted)
fig.text(.035,.715,'N  ·  rₛ',fontsize=11,weight='bold',color=ink)
for i,(ax,(group,key,sign,title,xlim)) in enumerate(zip(aa,[
    ('first','pair_cost',1,'Three labels after refit',(-1.1,8.4)),
    ('detail','four_effect',-1,'Four labels after refit',(-2.8,2.8)),
    ('detail','rounded',-1,'Fixed 2P + 6C vs P + Q',(-3,3))])):
    ax.set_title(title,fontsize=11.4,color=ink,weight='bold',loc='left',pad=9)
    ax.set_xlim(*xlim)
    ax.set_ylim(-.53,4.53)
    ax.axvline(0,lw=1.2,color='#516b7a')
    for j,k in enumerate(ids):
        v,e=rows[k][group][key][:2]
        v*=sign
        if j%2==0:ax.axhspan(4-j-.48,4-j+.48,color='#eff4f7',zorder=-1)
        color='#077868' if v>2*e else '#b64424' if v<-2*e else '#526c86'
        ax.errorbar(v,4-j,xerr=e,fmt='o',markersize=6,ecolor=color,color=color,capsize=4,lw=1.9)
        if not i:ax.text(-.48,4-j,labels[j],transform=ax.get_yaxis_transform(),ha='left',va='center',color=ink,fontsize=11)
    ax.set_xticks([0,2,4,6,8] if i==0 else [-2,-1,0,1,2])
    ax.set_yticks([])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,labelcolor=muted)
fig.text(.035,.095,'A and B are separate checkpoints at the same size and density. The 26-electron states already contain a compact layer.',fontsize=10,color=muted)
fig.text(.035,.048,'Exploratory paired estimates on archived configurations. The three comparisons use different controls.',fontsize=10,color=muted)
fig.savefig('curvature.png',dpi=144)
