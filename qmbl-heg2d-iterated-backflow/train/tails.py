import sys,glob,numpy as np
for t in sys.argv[1:]:
    e=np.concatenate([np.load(f)['e'] for f in sorted(glob.glob(f'sc/{t}.json.blocks/[0-9]*_*.npz'))])[:65536]/58*1e6;m=np.median(e);d=e-e.mean();s=np.sort(abs(d))[::-1]
    print(t,'mean %.2f se %.2f largest |dev| (uHa)'%(e.mean(),e.std()/256),s[:6].round(0),'signs',d[np.argsort(-abs(d))[:6]].round(0),'mean without the 10/50 largest %.2f %.2f'%(e[np.argsort(-abs(d))[10:]].mean(),e[np.argsort(-abs(d))[50:]].mean()))
    for k in (32,65,256): print('  Hill at',k,(1/np.mean(np.log(s[:k]/s[k]))).round(2),end='')
    print()
