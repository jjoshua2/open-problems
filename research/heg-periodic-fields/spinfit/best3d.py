from run import *
if __name__=='__main__':
    tag='profileB90'
    row=get('pathB90')['P30']
    sample('B90','profile',row,164005400,[16,848,4200,7])
    from audit import evaluate
    evaluate('B90',tag,1)
