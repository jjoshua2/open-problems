"""O-13: crossover vs 4/3 motion-amplitude interaction law at high density.
Own implementation from library formulas (motion-amplitude-interaction-law.md).
I in uHa/e. x=10/rs.
  power:     I = 150 x^(4/3)
  crossover: I = 253.198 x^(3/2)/(1+0.694804 sqrt(x))
Local exponent alpha = -d log I/d log rs = d log I/d log x.
  power: 4/3 exactly.
  crossover: alpha = 3/2 - (1/2) u/(1+u), u=0.694804 sqrt(x).
"""
import json, math
def power(rs): return 150.0*(10.0/rs)**(4/3)
def cross(rs):
    x=10.0/rs; return 253.198*x**1.5/(1+0.694804*math.sqrt(x))
def alpha_cross(rs):
    u=0.694804*math.sqrt(10.0/rs); return 1.5-0.5*u/(1+u)
rows=[]
for rs in [0.5,1,1.5,2,3,4,5,7,8,10,15,19.3,20,30]:
    p,c=power(rs),cross(rs)
    rows.append(dict(rs=rs,power=p,crossover=c,alpha_cross=alpha_cross(rs),
                     sep_pct=100*(p-c)/c, se_3sigma_pct=100*(p-c)/c/3))
    print(f"rs={rs:5} power={p:9.1f} cross={c:9.1f} alpha_x={alpha_cross(rs):.3f} sep={100*(p-c)/c:6.2f}% SE<={100*(p-c)/c/3:.2f}% for 3sigma")
# archived 42/rs1: 2495+-145, 2756+-187 (library page); slope rs8 1.142+-0.096
for name,val,se in [("42/1 run1",2495,145),("42/1 run2",2756,187)]:
    print(name, "power z=",round((power(1)-val)/se,2), "cross z=",round((cross(1)-val)/se,2))
w1,w2=1/145**2,1/187**2; mean=(2495*w1+2756*w2)/(w1+w2); se=math.sqrt(1/(w1+w2))
print(f"42/1 pooled {mean:.1f}+-{se:.1f} power z={(power(1)-mean)/se:.2f} cross z={(cross(1)-mean)/se:.2f}")
print(f"rs8 slope 1.142+-0.096: power z={(4/3-1.142)/0.096:.2f} cross alpha={alpha_cross(8):.3f} z={(alpha_cross(8)-1.142)/0.096:.2f}")
# where alpha=4/3: u/(1+u)=1/3 -> u=1/2 -> rs=10*(0.694804/0.5)^2
print("alpha=4/3 at rs=",10*(0.694804/0.5)**2)
# locked predictions 42e rs2,3,5: crossover central, band +-8% (family scatter ~6% max miss library page + margin)
lock={}
for rs in [2,3,5]:
    c=cross(rs); lock[str(rs)]=dict(crossover=c,band=[0.92*c,1.08*c],power=power(rs),
        kill_crossover_if_outside=[0.88*c,1.12*c])
    print("LOCK rs",rs,lock[str(rs)])
json.dump(dict(rows=rows,lock=lock,pooled_42_rs1=[mean,se]),open("/home/hatch/workspace/qmbl-o13-crossover/results.json","w"),indent=1)
