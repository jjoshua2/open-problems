# SPDX-License-Identifier: Apache-2.0
"""Two paired contrasts, both in microhartree per electron."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
def read(k):return json.loads(Path(k+'.json').read_text())
neural=read('neural')
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.25),gridspec_kw={'width_ratios':[1.08,1]})
fig.subplots_adjust(left=.065,right=.975,top=.73,bottom=.21,wspace=.43)
fig.text(.063,.91,'When does another amplitude term help?',size=17,weight='bold',color='#172f46')
fig.text(.063,.835,'26 electrons   /   Paired energy saved in µHa per electron   /   Positive values favor the change',size=11,color='#45556a')
for ax in (a,b):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors='#314352')
    ax.set_axisbelow(True)
a.grid(axis='y',color='#e3e9ef')
a.axhline(0,color='#90a0b0')
a.set_title('Extra amplitude over 8 steps of motion alone',loc='left',size=11,weight='bold',pad=12)
x=np.arange(5)/4
for i,(rs,col) in enumerate(zip([30,40,50],['#19589d','#bb5319','#007663'])):
    y,se=np.array([neural[f'n{rs}_{v}']['versus']['motion_only'] for v in x]).T
    a.errorbar(x+.025*(i-1),y,se,fmt='o-',ms=5,lw=1.7,capsize=3,color=col,label=rf'$r_s={rs}$')
a.legend(frameon=False,loc='upper left',ncol=1,fontsize=10)
a.set(xticks=x,xticklabels=['0','¼','½','¾','1'],ylim=(-4,39),xlabel='Strength of the capped starting term')
b.grid(axis='x',color='#e3e9ef')
b.set_title('16 steps against 8 at full strength, $r_s=50$',loc='left',size=11,weight='bold',pad=12)
b.axvline(0,color='#90a0b0')
p=read('pooled')
vals=[read(k)['all']['primary'] for k in ['bridge','repeat']]+[p['primary'],p['length'],p['coefficients']]
for i,(v,e) in enumerate(vals):
    b.errorbar(v,i,xerr=e,fmt='o',ms=7,lw=2,capsize=4,color=['#19589d','#19589d','#172f46','#007663','#bb5319'][i])
    b.text(8.65,i,f'{v:.2f}',va='center',fontsize=10,weight='bold',color='#263e50')
b.axhline(2.5,color='#d5dfe9')
b.set(yticks=range(5),yticklabels=['First run','Repeat','Pooled','Duration¹','Coefficients¹'],ylim=(4.5,-.5),xlim=(-.4,10.4),xticks=range(0,9,2))
fig.text(.063,.025,'Bars show one estimated standard error.   ¹ The two contributions add to the pooled gain. Duration also scales the amplitude.',fontsize=9,color='#45556a')
fig.savefig('comparison.png',dpi=165)
