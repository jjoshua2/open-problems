from guide_transfer import *
if __name__=='__main__':
    mu=get('profileB90')['stats']['T'][0]
    sample_guide('B90','profileB90',183005400,[16,864,4600,7],mu,90/mu,'matched')
