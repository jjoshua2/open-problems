from pathlib import Path
import sys
p=Path.cwd()
for name in ["binding_intervals.py","credited_free_independent.py","observables.py"]:
 src=(p/name).read_text()
 src="\n".join(line for line in src.splitlines() if "write_text(" not in line and "json.dump(dict(" not in line)
 print("REPLAY",name,flush=True)
 exec(compile(src,str(p/name),"exec"),{"__file__":str(p/name),"__name__":"__main__"})
