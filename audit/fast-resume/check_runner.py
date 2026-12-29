"""Probe whether ANY process has the plan runner's normally open log files open.
No file data is changed. Immediately drop each lease. Run on the original machine only.
"""
import fcntl, os, signal, sys
signal.signal(signal.SIGIO, signal.SIG_IGN)
for path in sys.argv[1:]:
    fd = os.open(path, os.O_RDONLY)
    try:
        try:
            fcntl.fcntl(fd, fcntl.F_SETLEASE, fcntl.F_WRLCK)
        except BlockingIOError:
            print(path, 'open')
        else:
            fcntl.fcntl(fd, fcntl.F_SETLEASE, fcntl.F_UNLCK)
            print(path, 'no open handles')
    finally:
        os.close(fd)
