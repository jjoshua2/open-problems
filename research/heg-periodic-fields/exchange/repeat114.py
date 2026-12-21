from directrun import *
if __name__=='__main__':
    tag='bare114_30';p=compact(tag,3.,2);p[:21]*=.8
    run(tag,p,'repeat114',84000114,h=(24,1024),burn=3600,thin=6)
