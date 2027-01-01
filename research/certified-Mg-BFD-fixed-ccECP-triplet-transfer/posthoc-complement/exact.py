from fractions import Fraction as F
import json
a,b,c,p,l=map(F,['-.458466','-.257970','-.317264','-.250000','-.239673'])
floor=min(a+p,b+c,c+l,2*l)
U=F('-.715926930733')
old=F('-.707909979001')
assert floor==F('-.708466') and floor-U==F('.007460930733') and old-floor==F('.000556020999')
assert old-U==F('.008016951732') and U>F('-.717000') and U>F('-.716436')
print(json.dumps(dict(complement=str(floor),new_U=str(U),later_triplet_gap=str(floor-U),old_above_new_floor=str(old-floor),upper_gain=str(old-U),original_primary='NONWIN',first_overall='unresolved'),indent=2))
