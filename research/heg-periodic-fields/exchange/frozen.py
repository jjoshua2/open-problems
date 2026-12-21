"""One reference geometry per dimension. No target data enter these values."""
from directrun import *
def frozen(d,n,r):
    tag='bf64_30' if d==2 else 'follow90'
    p=np.array(read('predict'+tag)['pure']['step'])
    N,R=(64,30) if d==2 else (54,90)
    p[:21]*=r/R;p[20]*=n/N
    p[21:]=[1.5*n/N,2.]
    return p
if __name__=='__main__':
    for i,tag in enumerate(sys.argv[1:]):
        y,d,n,t,r=info(tag)
        run(tag,frozen(d,n,r),'frozen'+tag,79000000+100*i,h=(16,640))
