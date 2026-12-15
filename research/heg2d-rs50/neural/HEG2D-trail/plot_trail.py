# SPDX-License-Identifier: Apache-2.0
"""Plot paired differences. All error bars refer to the specified contrast."""
from pathlib import Path
import numpy as np
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

here = Path(__file__).resolve().parent
report = json.loads((here/'path/report.json').read_text())
ink,teal,gold,blue = '#182e43','#00776b','#a35317','#4464a0'
plt.rcParams.update({'font.size':10.5,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c9d2da','axes.titleweight':'bold'})
fig = plt.figure(figsize=(13,7.5),facecolor='white')
gs = fig.add_gridspec(2,2,left=.105,right=.97,bottom=.13,top=.80,width_ratios=[.95,1.15],wspace=.29,hspace=.59)
a,b,c = fig.add_subplot(gs[:,0]),fig.add_subplot(gs[0,1]),fig.add_subplot(gs[1,1])
fig.text(.04,.932,'What changes when the displacement repeats?',fontsize=21,weight='bold')
fig.text(.041,.874,'26 electrons   /   square cell   /   rₛ = 50      •      Paired energy differences in µHa per electron      •      Negative favors the first rule',fontsize=11)
for ax in (a,b,c):
    ax.set_axisbelow(True)
    ax.grid(color='#e1e7ec',axis='x' if ax==a else 'y')
a.set_title('Linear minus quadratic scaling',loc='left',pad=13)
z = report['combined']['historical_linear-historical_quadratic']
a.axvline(0,color=ink,linewidth=.85)
ys = [12,11,10,9,8,7,5.5,4.5,3.5,2.5,1,0]
for i,(y,(m,se)) in enumerate(zip(ys,z['runs']+[report['raw']['total']['historical_linear-historical_quadratic']['pooled'],z['pooled']])):
    color = '#8796a4' if i<6 else teal if i<11 else ink
    a.errorbar(m,y,xerr=se,fmt='o' if i<10 else 'D',color=color,ms=5 if i<10 else 7,capsize=3,lw=1.7)
a.set_yticks(ys,['644931','644932','645051','645052','645181','645182','646311','646312','646313','646314','New four','All ten'])
a.axhspan(1.95,6.1,color='#e7f6f3',zorder=-1)
a.set_xlabel('Change at the original strength  t = 0.414',labelpad=10)
a.xaxis.set_major_locator(MaxNLocator(5))
raw = report['raw']['total']
def draw(ax,keys,ts,delta,color,label):
    m,se = np.array([raw[k]['pooled'] for k in keys]).T
    ax.errorbar(np.array(ts)+delta,m,yerr=se,color=color,label=label,fmt='o-',capsize=3,lw=1.6,ms=5)
b.set_title('Same path, different amplitude rules',loc='left',pad=12)
for offset,arm,color,label in [(-.006,'linear-t{}n{}_quadratic',teal,'Linear − quadratic'),(.006,'trap-t{}n{}_linear',gold,'Trapezoid − linear')]:
    draw(b,[f't{n}n{n}_'+arm.format(n,n) for n in (2,4,6)],[.2,.4,.6],offset,color,label)
b.set_xticks([.2,.4,.6],['0.2   /   2 steps','0.4   /   4 steps','0.6   /   6 steps'])
c.set_title('Repeated field versus compact reference',loc='left',pad=12)
for off,name,color,label in [(-.009,'full',blue,'Full pair rate'),(.009,'reduced',gold,'⅔ pair rate')]:
    draw(c,[name+str(i) for i in range(1,7)],np.arange(1,7)*.2,off,color,label)
c.set_xticks(np.arange(1,7)*.2)
c.set_xlabel('Total strength t  (step size 0.2)')
for ax in [b,c]:
    ax.axhline(0,color=ink,linewidth=.85)
    ax.margins(x=.09,y=.2)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,1.01),frameon=False,ncol=2,fontsize=9)
    lo,hi = ax.get_ylim()
    ax.set_ylim(lo,hi+.2*(hi-lo))
fig.text(.041,.027,'Shading marks the four new runs. Right panels use only those runs. Bars show ±1 estimated standard error. Comparisons share samples.',fontsize=10,color='#455b70')
fig.savefig(here/'comparison.png',dpi=160)
