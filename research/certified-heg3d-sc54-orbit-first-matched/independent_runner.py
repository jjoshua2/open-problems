from pathlib import Path
import sys,json
P=Path(sys.argv[1] if len(sys.argv)>1 else ".")
code=(P/"verify.py").read_text().split("N=54;")[0]
core=(P/"independent_core.py").read_text()
selected=json.loads((P/"selection.json").read_text())
rows={r["key"]:r for r in json.loads((P/"exact_rows.json").read_text())}
for tag in ("1","05"):
 for name in ("best","control","equal"):
  sys.argv=["audit",tag,name]
  scope={"N":54,"D":3,"K":251,"C":14,"SELECTION":selected,"SELECTED":selected[name],"EXPECTED":rows[tag+name],"PREVLOW":"2744482841/5000000000"if tag=="1"else"3.2383750917","PREVUP":"5488965683/10000000000"if tag=="1"else"3.2383750918"}
  exec(code,scope);exec(core,scope)
