from directrun import *
if __name__=='__main__':
    for i,tag in enumerate(sys.argv[1:]):
        p=compact(tag,3.,2);p[:21]*=.8
        run(tag,p,'soft'+tag,83000000+i*100,h=(20,896),burn=3000,thin=6)
