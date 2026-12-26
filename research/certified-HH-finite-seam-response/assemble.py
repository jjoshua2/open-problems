from pathlib import Path
import json
# Prior immutable witness parts as in block README; corrected old result, not historical rounded object.
w=json.loads(''.join(Path(f'witness{j}.part').read_text()for j in range(1,6)))
o=json.loads(Path('old_corrected_result.json').read_text())
Path('witness.json').write_text(json.dumps({'witness':w,'old':{'blocks':[{'L':b['L'],'upper_total':b['upper_total']}for b in o['blocks']]}}))
