import pandas as pd
import numpy as np
from pathlib import Path
import sys
def read(part):
    return pd.concat([pd.read_csv(f) for f in sorted(Path('work',part).glob('*.csv'))],ignore_index=True)
def summary(df):
    s=df[df.host=='SlaterG'].copy()
    print('n',len(s))
    for k in ['parent','K1','K2','K2F','K3','K4','K5','K6','split1','path1','first_plus','end1','split2','split2_pm','split2_loop','pm_no_order','path2','end2']:
        print("%12s med gap %9.4f rel gap/split %.3f beatsK2 %3d K4 %3d K6 %3d"%(k, np.median(1000*(s[k]-s.exact)/s.N),np.median((s[k]-s.exact)/(s.split2-s.exact)),sum(s[k]<s.K2-1e-8),sum(s[k]<s.K4-1e-8),sum(s[k]<s.K6-1e-8)))
    a,b=[df[df.host==parent].copy().reset_index(drop=True) for parent in ['U2','U2g']]
    for z in [a,b]:
        print('deltaF', np.median(1e3*z.deltaF),'fraction',np.median((z.K2-z.K2F)/(z.K2-z.exact)),'flip',np.nanmedian(z.flip),'K2 error',np.median(1e3*(z.K2-z.exact)/z.N))
    print('smaller',sum(b.deltaF<a.deltaF),'deg',sum(s.gap01<1e-7),'overlap <0.05',sum(s.ov<.05))
if __name__=='__main__':
    for part in sys.argv[1:]:summary(read(part))
