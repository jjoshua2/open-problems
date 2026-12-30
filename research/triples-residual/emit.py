"""Round-trip an exact JSON file through the workflow log, with a Git object check."""
import base64,hashlib,sys
from pathlib import Path
raw=Path(sys.argv[1]).read_bytes()
print("BLOB",hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest())
for k in range(0,len(raw),2400):
    print("VECTOR",k,base64.b64encode(raw[k:k+2400]).decode())
