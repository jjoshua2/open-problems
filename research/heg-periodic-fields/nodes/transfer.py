"""Compatibility entry point for the original transfer screen. See transport.py."""
if __name__ == '__main__':
    import sys
    from transport import run
    for item in sys.argv[1:]:
        run(item)
