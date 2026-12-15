# SPDX-License-Identifier: Apache-2.0
"""Render the paired evidence and scale controls from summary.json."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
parent=Path(__file__).resolve().parent
src=parent/'response2' if (parent/'response2').is_dir() else parent
doc=json.loads((src/'summary.json').read_text())
rows=doc['rows']
est=doc['estimates']
fig=plt.figure(figsize=(12,6.75),facecolor='#fafaf8')
ink='#152c40';blue='#226098';teal='#08796a';grey='#536779'
fig.text(.052,.91,'A single Gaussian improves both starting states',size=22,color=ink,weight='bold')
fig.text(.052,.85,'26 electrons   /   square cell   /   rₛ = 50      •      Paired changes from the previous charge model in µHa per electron',size=12,color=grey)
ax=fig.add_axes([.25,.225,.30,.48]); bx=fig.add_axes([.645,.225,.315,.48])
for a in (ax,bx):
    a.set_facecolor('#fafaf8')
    for sp in a.spines.values():sp.set_visible(False)
    a.tick_params(axis='both',length=0,labelsize=10,colors=grey,pad=6)
    a.axvline(0,color='#a2aeb7',lw=1)
    a.set_xlim(-3.45,.4)
    a.set_xticks([-3,-2,-1,0])
    a.grid(axis='x',color='#ccd4da',lw=.5)
    a.set_axisbelow(True)
models=[('twice','Repeat previous layer'),('wide','38 charge modes'),('static','Independent modes'),('linear','Coupled modes'),('free','34 free coefficients'),('smooth','8 radial coefficients'),('simple','2 radial coefficients'),('tuned','Real-space Gaussian')]
ax.set_yticks(range(8),[r[1] for r in models])
ax.set_ylim(7.6,-.7)
for i,(key,label) in enumerate(models):
    m,s=est[key+'-previous']['all']
    color=teal if key=='tuned' else blue
    ax.errorbar(m,i,xerr=s,fmt='o',color=color,capsize=3)
    ax.text(m-s-.12,i,f'{m:.2f}',ha='right',va='center',fontsize=9.5,color=color,weight='bold')
fig.text(.052,.76,'All 18 runs',color=ink,weight='bold',fontsize=14)
fig.text(.61,.76,'Gaussian on six fresh runs',color=ink,weight='bold',fontsize=14)
bx.set_ylim(5.5,-.5)
bx.set_yticks(range(6),['A1','B1','A2','B2','A3','B3'])
for j,seed in enumerate([643511,643512,643631,643632,643751,643752]):
    m,s=rows[str(seed)]['results']['tuned-previous']['value']
    bx.errorbar(m,j,xerr=s,fmt='o' if j%2==0 else 's',color=[blue,teal][j%2],capsize=4)
bx.set_xlim(-4.1,.4)
fig.text(.052,.12,'Lower is better. Bars show one estimated standard error. A and B identify starting checkpoints 310052 and 685120.',color=ink,size=10.5)
fig.text(.052,.07,'The Gaussian scale was fitted on separate training data after exploring earlier results. Correlated sampling, without a verifier score.',color=grey,size=10)
fig.savefig(parent/'compare.png',dpi=150)
