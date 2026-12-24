"""Restart the same fourth fit from alternating problematic and ordinary snapshots."""

from gas import Gas, measure
from plane import bank, data, np
from types import SimpleNamespace
import sys


def run(j, prior=False, cap=False):
    key = "fourGas128t1" + str(j)
    d = data(key)
    x, y = bank("day/" + key)
    freq = np.array(d["changes"]) / (x.shape[1] - 1)
    starts = []
    for flag in [True, False]:
        subset = x[(freq < 0.2) == flag]
        assert len(subset)
        starts.append(np.array([subset[i % len(subset), 250 + 400 * i] for i in range(8)]))
    starts = np.stack(starts, 1).reshape(16, 128, 2)

    def restart(self, rng, chains):
        assert chains == len(starts)
        return starts.copy()

    Gas.guarded = restart
    args = SimpleNamespace(
        name=("prior1" if prior else "recover1")+str(j), n=128, tw=j,
        seed=(761000 if prior else 760000)+100*j,
        chains=16, burn=1200 if prior else 1500, count=1024 if prior else 1792,
        rs=30, spin="gasP", fit="localGas128" if prior else "last128",
        step=.032, leaps=9, jitter=.18, legacy=False, restartSource=key,
    )
    if cap:
        args.name = "capped1" + str(j)
        args.seed = 762000 + 100*j
        args.fit = "cap128"
        args.step = .085
        args.leaps = 6
        args.burn = 1050
        args.count = 1536
    measure(args)


if __name__ == "__main__":
    run(int(sys.argv[1]), "--prior" in sys.argv, "--cap" in sys.argv)
