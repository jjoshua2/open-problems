"""Independent spin mixing control. Uniform exchange of an up and down coordinate is involutive."""
from prospect import *
import prospect,inspect
def run():
    s=inspect.getsource(prospect.build)
    s=s.replace('lowq/tri128.so','lowq/swap.so')
    s=s.replace("    subprocess.run", """    assert s.count('int mode=uni(rng)')==1
    s=s.replace('int mode=uni(rng)<.08?1:0;', 'int mode=uni(rng)<.2?2:(uni(rng)<.08?1:0);')
    s=s.replace('double la,sg,lv=eval', '''if(mode==2){
          copy_n(x,h,y);int u=int(m*uni(rng)),v=m+int(m*uni(rng));
          for(int j=0;j<D;j++)swap(y[u*D+j],y[v*D+j]);
       }
       double la,sg,lv=eval'''.replace('m*uni','(n/2)*uni').replace('v=m+','v=n/2+'))
    subprocess.run""")
    env=dict(vars(prospect));exec(s,env);env['build']()
    s=inspect.getsource(prospect.sample)
    s=s.replace('lowq/tri128.so','lowq/swap.so').replace('tri128_', 'sw128_').replace('run128_','sws128_')
    s=s.replace("ch,m,burn,thin=cfg['spec']","ch,m,burn,thin=[16,1152,6000,7];seed=188320000+1000*j")
    exec(s,env)
    for j in (0,1):env['sample'](j)
if __name__=='__main__':run()
