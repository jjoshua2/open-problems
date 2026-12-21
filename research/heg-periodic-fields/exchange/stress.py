"""Long warmup and preplanned start/time splits on the chosen 114-electron patch."""
from directrun import *
if __name__=='__main__':
    tag='bare114_30';p=compact(tag,3.,2);p[:21]*=.8
    run(tag,p,'long114',86000114,h=(32,1280),burn=5600,thin=7)
