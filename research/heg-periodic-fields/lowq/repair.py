"""Recenter only the profiled Padé direction using the original validation score. New sample for verification."""
from coeff import *
import mixed
def repair(id,seed):
    a=setup_case(id);c,G,b,H=geometry(a,samples(a))
    key='coupled' if a.n==54 else 'big';row=read('fit'+id)[key]
    v,d=project(a,c,G,b,'P30',['G','R','GR','GP','RP'],5.6 if key=='big' else 4.5)
    t=read('accuracy')[id+key]['heldRoot'][0]
    act=v+d*t
    q=dict(t=act,offset=a.offset+c@(a.t-act),shape='P30',opt=t)
    write('step'+id,q)
    mixed.test(id,'stepped',seed,[16,864,4200,6],q)
if __name__=='__main__':
    repair('B90',189005400)
    repair('S114',189011400)
