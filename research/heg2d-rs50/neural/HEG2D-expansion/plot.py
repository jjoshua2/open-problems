# SPDX-License-Identifier: Apache-2.0
"""Render selected margins from the saved report."""
import json
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
data=json.loads(Path('metrics/report.json').read_text())
from cases import SELECTED as keys
fig,ax=plt.subplots(figsize=(10,5.6))
fig.subplots_adjust(left=.25,right=.77,top=.79,bottom=.19)
ink='#162D46'
fig.text(.04,.912,'How far below the published variational energy?',color=ink,weight='bold',size=17)
fig.text(.04,.852,'Square 2D electron gas   /   Direct Monte Carlo estimates   /   Positive favors our candidate',color='#425e75',size=11)
ax.set_ylim(-.55,7.55)
ax.set_xlim(min(-17,min(data[s]['confirmation']['margin'][0] for s in keys)-15),251)
ax.set_yticks([])
ax.set_axisbelow(True)
ax.grid(axis='x',color='#dce4e9',lw=.8)
ax.xaxis.set_major_locator(MultipleLocator(50))
ax.axvline(0,color=ink,lw=1)
for i,s in enumerate(keys):
    r=data[s]
    n,_,a,b,rs=s.split('_')[:5]
    y=7-i
    mu,err=r.get('confirmation',r)['margin']
    color='#05776e' if mu>0 else '#ae3f22'
    ax.barh(y,mu,height=.44,color=color)
    ax.errorbar(mu,y,xerr=err,fmt='none',ecolor=ink,capsize=4,lw=1.6)
    ax.text(-.405,y,f'{n} e⁻',transform=ax.get_yaxis_transform(),va='center',color=ink,weight='bold',fontsize=11)
    ax.text(-.26,y,f'{a}↑ {b}↓',transform=ax.get_yaxis_transform(),va='center',color=ink,fontsize=10)
    ax.text(-.06,y,rs,transform=ax.get_yaxis_transform(),va='center',color=ink,ha='right')
    ax.text(1.035,y,f'{mu:+.1f} ± {err:.1f}',transform=ax.get_yaxis_transform(),va='center',color=color,weight='bold',fontsize=11)
for x,t in [(-.405,'SIZE'),(-.26,'SPIN'),(-.10,'rₛ'),(1.035,'MARGIN  (µHa/e⁻)')]:
    ax.text(x,1.035,t,transform=ax.transAxes,color='#526777',size=9,weight='bold')
ax.spines[:].set_visible(False)
ax.tick_params(length=0,labelcolor='#435d73',pad=6)
ax.set_xlabel('Reference minus candidate  (µHa per electron)',color=ink,labelpad=8)
fig.text(.04,.034,'Whiskers include one standard error from both energies. Each case uses 20,480 fresh measurements. Research estimates only.',size=9,color='#435d73')
fig.savefig('margins.png',dpi=150)
