"""Referee program 6: verdict.csv.  Registers min(listed, my own floor with the same certificate) only if it beats the registry (read live) and lies below every known energy."""
import csv,re
from fractions import Fraction as Fr
from decimal import Decimal
D="/home/user/open-problems/research/proved-bounds/dilute-gas/"
def num(s): m=re.search(r'-?\d+/\d+|-?\d+\.\d+|-?\d+',s); return Fr(m[0])
best={}
for l in open('/tmp/ri2/CERTIFIED_LOWER_BOUNDS.md').read().replace('−','-').split('\n'):
    c=[x.strip().strip('`') for x in l.strip('|').split('|')]
    if not l.startswith('| ') or len(c)<5 or not c[0].startswith('HEG') : continue
    try: v=num(c[1]); tot=num(c[2])
    except Exception: continue
    if c[0] not in best or v>best[c[0]][0]: best[c[0]]=(v,c[3],tot)
E={}
for r in csv.DictReader(open('/tmp/progress.csv')):
    es=[float(x) for x in (r['listed_energy'],r['our_energy']) if x]; E[r['instance_id']]=min(es) if es else None
out=[];cnt={}
for r in csv.DictReader(open(D+"breaker/ref_floors.csv")):
    i=r["instance"]; f=min(Decimal(r["listed"]),Decimal(r["my_floor_same_cert"])); N=int(i.split("_")[1]); reg=best.get(i); e=E.get(i); why=[]
    assert f==Decimal(r["listed"]),i
    ok=True
    if e is None: why.append("no energy in progress.csv")
    elif float(f)>=e: ok=False; why.append("above known energy %s"%e)
    if reg and abs(reg[2]/reg[0]-N)>Fr(1,1000): why.append("registry total/N odd")
    if reg and Fr(str(f))<=reg[0]:
        ok=False; why.append("listed floor %s is sound but registered floor %s (%s) is better"%(f,float(reg[0]),reg[1]))
        if Fr(r["my_best"])>reg[0]: why.append("own extra not in the author's table: certificate %s with T_F gives %s (one program only)"%(r["my_cert"],r["my_best"]))
    elif reg: why.append("sound; recomputed %s; beats registered %s (%s)"%(r["my_floor_same_cert"],float(reg[0]),reg[1]))
    else: why.append("sound; recomputed %s; first floor"%r["my_floor_same_cert"])
    out.append([i,str(f) if ok else "",r["listed_cert"],"; ".join(why)]); k=("register" if ok else "do not")+(" first" if not reg else " better" if ok else ""); cnt[k]=cnt.get(k,0)+1
    if not ok or len(why)>1: print(i,ok,why)
w=csv.writer(open(D+"breaker/verdict.csv","w")); w.writerow(["instance","floor_to_register","certificate","reason"]); w.writerows(out); print(len(out),cnt)
print("hold-back:",[o[0] for o in out if o[0] in ("HEG3D/rect-3x3x2_36_P_18_18_5","HEG3D/bcc_27_P_27_0_2")])
