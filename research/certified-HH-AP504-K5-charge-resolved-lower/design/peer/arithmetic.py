import json
from fractions import Fraction as F
from pathlib import Path
from itertools import product
W=[1200,3000,3600,3000,1200];D=[300,8100,15600,8100,300];T=[2000,4000,4000,2000];S=12000;M=8;Q=2*10**12;q=10**16
assert sum(W)==S
maxde=sum(F(16*w*4,5)+d for w,d in zip(W,D))
assert maxde==186000
def rowbound(mmax):
    # Hopping at most eight directed neighbors (one per spin, per adjacent bond);
    # down factor max(16,mmax), while 2up <=4q.
    diag=2*(maxde+5*S*mmax)*q
    hops=8*2*max(T)*q
    ladders=8*S*(4+max(16,mmax))*q
    return int(diag+hops+ladders)
r=rowbound(9);rtail=rowbound(51);den=2*S*q
assert max(r*Q,1000*r+287*den,rtail)<2**127
assert 2*r*den<2**255
upper=F(maxde,S) # rho=min row ratio <= zero phonon row, offdiag negative
lo=F(-287,1000)
assert lo*Q==int(lo*Q)
assert 504*max(abs(lo*Q),upper*Q)+F(59,10)*504*Q<2**63
assert all(w*(5-2*n)>0 for w in W for n in range(3))
counts={}; ph=sp=0
for word in product(range(4),repeat=5):
    a=sum(x&1 for x in word);b=sum(x>>1 for x in word);counts[a,b]=counts.get((a,b),0)+1
    assert (sum((x^3)&1 for x in word),sum((x^3)>>1 for x in word))==(5-a,5-b);ph+=1
    assert (sum((x>>1)&1 for x in word),sum((x&1) for x in word))==(b,a);sp+=1
assert sum(counts[k] for k in [(2,2),(3,3),(2,3),(3,2)])==400
print(json.dumps({'max_de':str(maxde),'abs_rr_box_bound':str(r),'abs_rr_tail_probe_bound':str(rtail),'den_max':str(den),'cross_bits':(2*r*den).bit_length(),'scaled_rr_bits':(r*Q).bit_length(),'ratio_tick_lo':str(lo*Q),'ratio_tick_hi':str(upper*Q),'dp_steps':504,'dp_starts':256,'selected_words':400,'PH_spin_count':[ph,sp], 'candidate_ratio_evaluated':False,'dp_run':False},indent=2))
