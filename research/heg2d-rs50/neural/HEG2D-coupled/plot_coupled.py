# SPDX-License-Identifier: Apache-2.0
"""Visualize the learned radial kernel and isolate the amplitude ablations."""
from replay_coupled import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def plot():
    res=json.loads((root/'final.json').read_text())
    d=json.loads((root/'compressed.json').read_text())
    p=np.array(d['p'][:6])/d['n']
    radius=np.linspace(0,4,800)
    b=np.array([.65,1.,1.6,2.5,4.,6.5])
    terms=np.pi/(6*26)*100*radius[:,None]*p*np.exp(-4*np.pi/26*radius[:,None]**2*b)
    net=terms.sum(1)
    print('peak at',radius[net.argmax()],'height',net.max())
    fig,(left,right)=plt.subplots(1,2,figsize=(12.2,5.3),gridspec_kw={'width_ratios':[.92,1.1]})
    navy='#192f49';teal='#00776d';clay='#b64e1c'
    fig.subplots_adjust(left=.08,right=.98,top=.76,bottom=.24,wspace=.48)
    fig.text(.038,.914,'One displacement field can also set the amplitude',color=navy,weight='bold',fontsize=17)
    fig.text(.038,.847,'26-electron square cell    /    $r_s=50$    /    frozen neural checkpoints',color='#50647a',fontsize=11)
    left.axhline(0,lw=.9,color='#8e9baa')
    for y,label,c in [(terms[:,:5].sum(1),'Five inward terms','#869bb4'),(terms[:,-1],'Short-range offset',clay),(net,'Net inward motion',teal)]:
        left.plot(radius,y,label=label,lw=2.6 if c==teal else 1.5,color=c)
    left.set_xlabel('Pair separation in units of $r_s$',color=navy)
    left.set_ylabel('Motion per step (% of $r_s$)',color=navy)
    left.set_xlim(0,4)
    left.set_title('A single pair, nearest image',loc='left',color=navy,pad=13,fontsize=12,weight='bold')
    left.legend(loc='upper right',fontsize=9,frameon=False)
    right.set_title('Energy change from the two-scale state',loc='left',color=navy,pad=13,fontsize=12,weight='bold')
    right.axvline(0,color='#687a89',lw=1)
    for j,(key,c,label) in enumerate([('development',teal,'Four development runs'),('confirmation',clay,'Two confirmation runs')]):
        for i,model in enumerate(['pair','diagonal','moderate','motion','weak']):
            x,err=res[key]['summary'][model+'-base']['pooled']
            right.errorbar(x,i+(j-.5)*.26,xerr=err,fmt='o',ms=6,lw=1.8,capsize=3,color=c,label=label if i==0 else None)
    right.set_yticks(range(5),['Pair only','Separate squares','Full matrix','Motion squared','Full, lighter penalty'])
    right.set_ylim(4.6,-.6)
    right.set_xlabel('µHa per electron    /    lower is better',color=navy)
    for ax in [left,right]:
        ax.tick_params(length=0,pad=6,labelsize=9.5,colors=navy)
        ax.grid(axis='x',color='#e2e7eb',lw=.7)
        ax.set_axisbelow(True)
        for sp in ax.spines.values():sp.set_visible(False)
    right.legend(loc='upper center',bbox_to_anchor=(.38,-.24),ncol=2,frameon=False,fontsize=9)
    fig.text(.05,.06,'Bars show ±1 estimated standard error.',color='#50647a',fontsize=9)
    fig.savefig(here/'comparison.png',dpi=160)
if __name__=='__main__':plot()
