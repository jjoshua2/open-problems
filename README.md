# Packed J1-J2 states (index item Q-19)

Each folder in `packed/` holds one open-square state as its spin-multiplet blocks. `build.py` turns it into the leaderboard verifier's MPS file, bit for bit the file that was scored. `finish.py` does that, uploads the file to a public release of jjoshua2/qmbl-artifacts and writes the AI model name into each entry. The code that made the states is on branch `claude-q19-dmrg-20261223`, in `research/j1j2-su2-dmrg/`.

```
python3 -m venv v && v/bin/pip install numpy h5py==3.16.0
v/bin/python finish.py "AI MODEL NAME" 8x8-0.5 8x8-0.8
```
