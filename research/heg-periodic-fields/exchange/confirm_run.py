from directrun import *
if __name__=='__main__':
    for i,tag in enumerate(['bare74_30','bf64_30','follow60','crystal64_30']):
        run(tag,compact(tag),'check'+tag,82000000+i*100,h=(24,896),burn=3200,thin=6)
