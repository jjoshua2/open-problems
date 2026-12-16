# SPDX-License-Identifier: Apache-2.0
"""Extract target metadata and references only from an externally downloaded QMBL API snapshot."""
import sys,json
from pathlib import Path
data=json.loads(Path(sys.argv[1]).read_text())
rows={t['instance_id']:t for t in data['targets'] if t['instance_id'] in
      ['HEG2D/square_'+s for s in ['26_P_13_13_50','21_P_21_0_40','42_P_21_21_1','42_P_21_21_5']]}
out={k:{j:t[j] for j in ['params','boundary','best_variational','url','verifier']} for k,t in rows.items()}
Path('references.json').write_text(json.dumps(dict(built=data['built'],targets=out),indent=2)+'\n')
