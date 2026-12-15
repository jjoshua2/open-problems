# SPDX-License-Identifier: Apache-2.0
from replay_evolve import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
def plot(summary):
    colors=['#72829a','#117b78','#ae4a1e']
    labels=['Six earlier runs','Two direct runs','Four mixture runs']
    fig,axs=plt.subplots(1,2,figsize=(12,5.6),gridspec_kw={'width_ratios':[1.12,1]})
    fig.subplots_adjust(left=.18,right=.97,bottom=.21,top=.76,wspace=.52)
    fig.text(.035,.924,'Which part of the wavefunction lowered the energy?',weight='bold',fontsize=17,color='#18283d')
    fig.text(.035,.862,'26 electrons   /   $r_s = 50$   /   paired differences in µHa per electron   /   lower is better',fontsize=11,color='#344762')
    for ax,title,items in zip(axs,['Change from the previous Gaussian','Change from the eight-step path'],[
        [('pathInitial-tuned','Initial amplitude only'),('path-tuned','Along the path'),('deep-tuned','12-step variant'),('split-tuned','Two length scales')],
        [('leading-path','Leading term only'),('pathRound-path','Integer coefficients'),('split-path','Two length scales')]]):
        ax.set_title(title,loc='left',fontweight='bold',fontsize=11,pad=13)
        ax.axvline(0,color='#657281',lw=1)
        for i,(key,_) in enumerate(items):
            for j,group in enumerate(['archive','target','mixture']):
                row=summary[group]['summary'].get(key)
                if row:
                    x,se=row['total']
                    ax.errorbar(x,i+.19*(j-1),xerr=se,fmt='o',color=colors[j],ms=6,capsize=3,lw=1.6)
        ax.set_yticks(range(len(items)),[t for _,t in items],fontsize=10)
        ax.set_ylim(len(items)-.55,-.55)
        ax.tick_params(length=0,pad=7,colors='#344762')
        ax.grid(axis='x',color='#dee3e7',linewidth=.6)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():spine.set_visible(False)
    fig.legend([Line2D([],[],color=c,marker='o') for c in colors],labels,ncol=3,loc='lower center',bbox_to_anchor=(.5,.065),frameon=False)
    fig.text(.5,.038,'Bars show ±1 estimated standard error. The leading-term control was evaluated on the first two sample groups.',ha='center',fontsize=9,color='#44566b')
    fig.savefig(here/'comparison.png',dpi=155)
if __name__=='__main__':plot(json.loads((out/'summary.json').read_text()))
