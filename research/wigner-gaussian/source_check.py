"""Run on a trusted openai/math checkout of the pinned revision. No Lean build."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

PIN = "a2bbc6fd79ca59f967fa6599169d1e688ca75185"
FOLDER = "An-atomic-certificate-for-triangular-lattice-universal-optimality-September-26-2026"


def main(root):
    assert __debug__
    def git(*args):
        return subprocess.check_output(["git","-C",str(root),*args],text=True).strip()
    part = "lean/OAI/Analysis/Triangular"
    assert git("rev-parse","HEAD") == PIN
    assert git("rev-parse","HEAD:"+part) == "f7732170666cf0b62828072f8c2ed16420a638d5"
    assert not git("status","--porcelain","--",part,"lean/ComparatorChallenges","preprints/"+FOLDER)
    paths = git("ls-tree","-r","--name-only","HEAD",part).splitlines()
    assert len(paths) == 276
    for path in paths:
        assert path.endswith(".lean")
        src = (root/path).read_text()
        assert not re.search(r"\b(sorry|admit|axiom|native_decide)\b",src), path
    print("Pinned OpenAI source", PIN)
    print(len(paths), "Lean files scanned textually in", part)
    for name in ("AtomicGaussian","TriangularGaussian","TriangularEnergy"):
        spec = json.loads((root/"lean/ComparatorChallenges"/(name+".json")).read_text())
        module = spec["solution_module"]
        source = (root/"lean"/(module.replace(".", "/")+".lean")).read_text()
        for target in spec["theorem_names"]:
            assert "theorem "+target.split(".")[-1]+" " in source
            print(module, target)
    print("Text and metadata checks only. No Lean kernel or comparator execution.")
    folder = root/"preprints"/FOLDER
    checker = folder/"verification/check_certificate.py"
    digest = hashlib.sha256(checker.read_bytes()).hexdigest()
    assert digest == "5689152e970b652a8e40c3c120eda3b45320c8745968a5cb416fa9b9dbdc5385"
    assert digest == json.loads((folder/"verification/CERTIFICATE.json").read_text())["checker"]["sha256"]
    r = subprocess.run([sys.executable,"-I","-B",str(checker)],cwd=folder,
                       check=True, capture_output=True)
    assert r.stdout == b"" and r.stderr == b""
    print("Finite Python certificate passed, exit 0, no output.", digest)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
