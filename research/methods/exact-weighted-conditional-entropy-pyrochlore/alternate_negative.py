from fractions import Fraction as F
s={0,1,2};H={frozenset((0,1)):F(1)}
r0=conditional_reference(F(1,2),0,0,0);r1=conditional_reference(F(1,2),1,F(1),0)
def bad(fn):
 try:fn()
 except (AssertionError,ValueError,TypeError):return
 raise AssertionError('malformed accepted')
# Nonuniform order mixture at roots yet all total weights1, and no local cycle is needed to be invalid.
o1={0:0,1:1,2:2};o2={0:1,1:2,2:0}
bad(lambda:conditional_cover(s,[(0,[],F(1),r0,o1),(1,[0],F(1),r1,o1),(2,[],F(1),r0,o2)],H,1))
bad(lambda:conditional_cover(s,[(0,[],1,r0),(1,[0],1,r1),(2,[],1,r0)],H,1,order={0:0,1:1,2:1}))
bad(lambda:conditional_cover(s,[(0,[],1,r0),(1,[0],1,r0),(2,[],1,r0)],H,0,order=o1))
bad(lambda:fractional_cover(s,[(s,1,0,{frozenset((0,3)):1})],{},0))
bad(lambda:verify_reserve({'a':1},[(1,{'a':1},2,1)]))
bad(lambda:weighted_line([(F(3,2),(1,2)),(F(-1,2),(2,3))]))
bad(lambda:class_cut(F(-1),F(-2),(1,1)))
bad(lambda:exp_interval(F(13)))
# test strict slope truncation, not exactly zero.
assert class_cut(0,1,(F(-1,2),1),100)==F(99,100)
print('9 alternate fail-closed domain checks and exact slope truncation PASS')
