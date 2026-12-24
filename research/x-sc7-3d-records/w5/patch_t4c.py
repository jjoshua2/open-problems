
s=open('train4.py').read()
s=s.replace('    dt = dt * rate\n','''    dt = dt * rate
    QCAP = float(os.environ.get("QCAP", 0))
    if QCAP and q > QCAP: dt = dt * (QCAP / q)
    PCAP = os.environ.get("PCAP", "")
    if PCAP:
        lim = np.full(len(dt), np.inf)
        for item in PCAP.split(","):
            nm, v = item.split(":"); lim[NAMES == nm] = float(v)
        big = np.abs(dt) > lim
        if big.any(): dt = dt * (lim[big] / np.abs(dt[big])).min()
''',1)
open('train4.py','w').write(s)
print('ok')
