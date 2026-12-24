import numpy as np, glob
for tag in ('star','pr52'):
    fs=sorted(glob.glob(f'blocks_{tag}/block_*.npz'))
    lp=np.concatenate([np.load(f)['logpsi'] for f in fs],1)
    e=np.concatenate([np.load(f)['eloc'] for f in fs],1)
    nb=lp.shape[1]//4
    print(tag, 'blocks', len(fs))
    print(' logpsi chain means', np.round(lp.mean(1),2))
    q=lp.shape[1]//4
    print(' logpsi by quarter', [np.round(lp[:,i*q:(i+1)*q].mean(0).mean(),2) for i in range(4)])
    print(' E by quarter', [np.round(e[:,i*q:(i+1)*q].mean(),1) for i in range(4)])
    print(' E chain means', np.round(e.mean(1),1))
    print(' log quarter uniform/compr', [ (round(lp[0::2,i*q:(i+1)*q].mean(),2), round(lp[1::2,i*q:(i+1)*q].mean(),2)) for i in range(4)])
