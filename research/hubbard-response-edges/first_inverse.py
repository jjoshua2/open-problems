"""Invert the increasing transition curve at selected U. Python standard library only."""
from fractions import Fraction as F
from first_uniform import bracket
import csv

def crossing(U):
    den=10**15
    a,b=-(den*7//20),-(den*3//10)
    while b-a>1:
        m=(a+b)//2
        if sum(bracket(F(m,den)))<2*U:a=m
        else:b=m
    while bracket(F(a,den))[1]>=U:a-=1
    while bracket(F(b,den))[0]<=U:b+=1
    def fmt(x):return '-0.'+str(-x)
    assert F(fmt(a))==F(a,den) and F(fmt(b))==F(b,den)
    assert b-a<=2
    return U,fmt(a),fmt(b)
if __name__=='__main__':
    with open('first_inverse.csv','w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['U','lower_p','upper_p'])
        for u in map(F,["3.1","3.5","4","4.5","4.8"]):
            line=crossing(u)
            w.writerow(line)
            print(*line)
