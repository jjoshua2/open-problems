# SPDX-License-Identifier: Apache-2.0
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from report import np,Path,json,dev,held
data=json.loads(Path('prediction.json').read_text())
for k in ('cap','zero'):
    data[k]=json.loads(Path(k+'_motion.json').read_text())['full']
navy='#163349'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy})
fig,ax=plt.subplots(figsize=(10,7.4))
fig.subplots_adjust(left=.30,right=.86,top=.84,bottom=.13)
fig.text(.04,.93,'One density rule across 14 tests',fontsize=20,weight='bold')
fig.text(.04,.88,'Estimated savings versus P + Q in µHa per electron. Points to the right favor the density rule.',fontsize=11)
ax.set_xlim(-25,36)
ax.set_ylim(-.6,16.5)
ax.axvline(0,color=navy,lw=1.2)
ax.set_xticks([-20,-10,0,10,20,30])
ax.grid(axis='x',lw=.8,color='#dde4e8')
ax.set_yticks([])
ax.spines[:].set_visible(False)
ax.tick_params(length=0)
for start,group,color,title in [(15,held,'#00756c','New size and density combinations'),(10,dev,'#426994','Earlier cases used to choose the rule'),(1,['cap','zero'],'#ae4923','Density extrapolation on neural backflow')]:
    ax.text(-.44,start+1,title,ha='left',va='center',transform=ax.get_yaxis_transform(),weight='bold',fontsize=11,color=color,bbox=dict(fc='white',ec='none',pad=1))
    for i,k in enumerate(group):
        a,err=data[k]['reciprocal']['vs_reference']
        y=start-i
        ax.errorbar(a,y,xerr=err,fmt='o',ms=6.5,color=color,elinewidth=1.6,capsize=3)
        if k in ('cap','zero'):
            label='26    rₛ = 50    '+('capped' if k=='cap' else 'removed')
        else:
            n,_,u,d,r=k.split('_')
            label=f'{n}    rₛ = {r}    '+('polarized' if d=='0' else 'balanced')
        ax.text(-.43,y,label,va='center',fontsize=10,transform=ax.get_yaxis_transform())
        ax.text(1.02,y,f'{a:+.2f} ± {err:.2f}',va='center',fontsize=10,transform=ax.get_yaxis_transform(),color=color)
fig.text(.04,.046,'Bars show one paired standard error. The two 50 cases also use a different starting wavefunction.',fontsize=10)
fig.savefig('comparison.png',dpi=155)
