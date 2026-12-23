from check import State, check, cusp, read, save


def test():
    for n, key in [(54, "fits1"), (64, "fitt1")]:
        s = State(n)
        s.p[:] = read("release/data/" + key)["p"]
        s.p[102:104] = [1.0, 8.0]
        z = check(s)
        z["cusp"] = cusp(s)
        print(n, z, flush=True)
        assert z["raiseError"] < 1e-9 and z["energy"] < 0.005 and z["trace"] < 0.003
        assert abs(z["cusp"]["residual"]).max() < 0.001
        save("cusp" + str(n), dict(p=s.p, checks=z))


if __name__ == "__main__":
    test()
