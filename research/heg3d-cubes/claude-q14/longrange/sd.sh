cd /home/claude/q14c; python3 - <<'P'
import os,re,json,glob
live={'162_10':-53505.7,'162_20':-31514.1,'114_20':-31525.8,'114_2':4976.9,'114_0.5':3486682.3,'66_10':-53772.6,'66_20':-31656.5,'66_5':-76487.4,'66_2':-2615.8,'66_1':572036.3,'114_10':-53564.8,'114_5':-75802.8,'114_1':599798.2,'162_5':-77455.1,'162_1':555085.4,'246_1':593257.4,'246_5':-75839.9}
def last(f): L=[l for l in open(f) if ' E ' in l] if os.path.exists(f) else []; return L
for k,v in live.items():
    L=last(f'runs/d{k}.log')
    if not L: continue
    e=float(re.search(r'E (\S+)',L[-1]).group(1)); o=last(f'../q14/runs/c{k}.log'); oe=float(re.search(r'E (\S+)',o[-1]).group(1)); tr=[re.search(r'trapped (\d+) of (\d+)',open(f'runs/d{k}.{x}').read()).group(0) if os.path.exists(f'runs/d{k}.{x}') else '-' for x in ('crowd','drop')]
    J=[]
    for i in (1,2):
        f=f'runs/v_{k}_s{i}.json'
        if os.path.exists(f):
            c=json.load(open(f)); g=c['gates']+c['physics_gates']; J.append(f"{c['energy_per_site']*1e6:.1f}({c['sigma_per_site']*1e6:.1f}) q={c['qualified']} {[x['name'] for x in g if x.get('status')=='fail' or x.get('pass') is False]}")
    print(k,L[-1].split(' sd')[0],f'| short-range {oe} live {v} | gain vs live {v-e:.0f} |',*tr,'|',*J)
P
L=$(ls -t runs/*.log | head -1); echo "$L: $(tail -n1 $L | cut -c1-90)"; pgrep -f queueG.sh >/dev/null || echo DEAD; date +%H:%M
