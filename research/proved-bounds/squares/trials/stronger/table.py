import re
print("| run | J2, L | operators | moments, after reduction | blocks | dual | floor | proved | s/step | peak GB |\n|---|---|---|---|---|---|---|---|---|---|")
for l in open("runs/log.tsv"):
    f=l.rstrip("\n").split("\t"); g=lambda k:next((x[len(k):].strip() for x in f if x.startswith(k)),"")
    sp=next(x for x in f if x.endswith("s/step"))
    print("|",f[0],"|",f[1].replace("J2=",""),"| `"+f[2].replace("|","or")+"` |",g("moments"),"|",g("blocks"),"|",g("dual"),"|",g("floor"),"|",g("proved"),"|",sp.split()[0],"|",f[-1].split()[0],"|")
