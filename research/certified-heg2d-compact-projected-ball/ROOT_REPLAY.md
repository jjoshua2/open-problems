# Independent frozen replay

`python replay.py` reproduced all four exact rational outward floors identically, and all selected metadata, rational totals, norm and prior/matched control comparisons were checked. Use the following command for the optional projected-kernel audit to avoid the package's `select.py` shadowing Python's standard-library `select` during SciPy import:

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I -c 'import select,sys,runpy;sys.path.insert(0,".");runpy.run_path("audit_projected.py",run_name="__main__")'
```

Root audit passed all exact rational Hankel control sums and the optional independent numerical projection diagnostics. The original frozen manifest was retained unchanged. Future packages rename the selection script to avoid this collision.
