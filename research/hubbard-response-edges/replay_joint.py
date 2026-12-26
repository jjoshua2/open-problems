"""Reproduce the research tables from archives in an empty temporary directory."""
from pathlib import Path
import csv,os,shutil,sys,subprocess,tempfile
import numpy as np

RUN={'joint.py':'joint.csv','windows.py':'windows.csv','modes.py':'modes.csv',
     'scan_local.py':'radii.csv','extra.py':'extra.csv','curvature.py':'curvature.csv',
     'scale_test.py':'scale_test.csv','blur_test.py':'blur_test.csv','distill.py':'distill.csv',
     'energy_fit.py':'energy_fit.csv'}
INPUTS=['runs','translations','joint-edges','16_933_fresh','32_933_fresh','training_edges',
        'ratio16','ratio32','smooth16','smooth32','blur16','blur32']

def compare(ref,test):
    def read(p):
        with p.open(newline='') as stream:return list(csv.DictReader(stream))
    a,b=map(read,(ref,test))
    assert len(a)==len(b)>0,(ref,len(a),len(b))
    for i,(x,y) in enumerate(zip(a,b)):
        assert x.keys()==y.keys()
        for k in x:
            if x[k]==y[k]:continue
            if k in ('weights','coefficients'):
                u,v=map(lambda t:np.fromstring(t,sep=' '),(x[k],y[k]))
            else:u,v=float(x[k]),float(y[k])
            np.testing.assert_allclose(u,v,atol=5.e-11,rtol=5.e-9,err_msg=f'{ref} {i} {k}')
    print(ref.name,len(a),'reproduced',flush=True)

def main():
    here=Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as q:
        root=Path(q)
        for src in [*RUN,'analyze.py',*(p+'.npz' for p in INPUTS)]:
            shutil.copyfile(here/src,root/src)
        for src,tbl in RUN.items():
            subprocess.run([sys.executable,src],cwd=root,env={**os.environ,'OPENBLAS_NUM_THREADS':'1'},
                           stdout=subprocess.DEVNULL,check=True)
            compare(here/tbl,root/tbl)
        # The old and new unfiltered translation measurements agree chain by chain.
        with (here/'translations.csv').open() as f:
            prior=list(csv.DictReader(f))
        with (root/'joint.csv').open() as f:
            latest=list(csv.DictReader(f))
        for name,v in [('two','0+1'),('eight','0+1+2+3+4+5+6+7')]:
            for seed in ('735','791','holdout'):
                a,=[r for r in prior if r['ly']=='32' and r['shifts']==v and r['seed']==seed]
                b,=[r for r in latest if r['ly']=='32' and r['state']==name and r['seed']==seed.replace('holdout','reused')
                      and r['alpha']=='0.06' and r['estimator']=='individual']
                for suffix in ('','_se'):
                    assert abs(float(a['delta'+suffix])-float(b['shift'+suffix]))<1.e-12
    print('all previous shifts agree')
if __name__=='__main__':main()
