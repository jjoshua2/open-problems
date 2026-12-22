from restore import *
if __name__=='__main__':
    p=np.array(load('tunehexspiral0')['p'])
    sample('spiral',1,p,(12,380,2400,6))
    project('hexspiral1',1)
