# Fixed coherent Bose tile seam response: pretarget qualification stop

The trial was reserved prospectively in f0d03eed79766e6309493e39f6bf349c68ee4688, using an unchanged frozen donor and one fixed response Phi=(84I+5T) q tensor q. Scientific gates were a conservative gain ≥0.01/site in BOTH L12 and L20, and a 10% nominal-gap closure stretch. None was tested. Prior valid variational upper bounds remain unchanged.

## Actual pretarget outcome

- Lane A source SHA256 892cdbe651f34a023f70b2eb307b053068c7e87fb6f2d24cb6766520a5e33f3c, independent source review SHA256 9fcbf1a1ef6bbaeb88a5ad238b2577ac3022b4361da2e9c5de82bc5ca02473df. Exact command g++ -std=gnu++17 -O2 checker.cpp -lgmp -o checker, one CPU, AS 256 MiB, failed exit 1 after 12.173 s: virtual memory exhausted: Cannot allocate memory. Child HWM 236810240 bytes. No A generic fixture or target.
- Independent Lane B native source SHA256 9c6dd2fc6f63d5d4052184efbe8476054185b9eec2864381391e9e6a85fb3f6e and adapter SHA256 95da9e67e723a3c6af988aa681f34d9ba215a85300322ea7d33acac2095412f3, independent static review 23d0199d29fec34c4790b9aac9976be497bb78512bc1922b9a1ac39a89fcfff9. Compile exit 0, 11.215 s, HWM 225828864 B; generic exit 0, .696 s, child HWM 34725888 B. All 23 generic cases match locked positive/negative roster. Fixed unrelated representative 16315 nonzero masks, 224030 allowed hop visits/155094 supported, 89609 allowed/supported directed raise visits; per-edge/site full nonzero census. Timings ZDK=.066749s, R8=.0300577s, pair=.210225s, global=.0748167s. Fixed forecast at generic finish approximately149.7 s (<550 s). This qualifies B's unrelated fixture only.
- External sampled process RSS monitor observed only wrapper in its sampled process-tree snapshot; do not interpret these small values as complete aggregate RSS measurement. Child HWM and enforced 256 MiB AS are recorded. No target authorization files or donor chunk files were in either lane. No target calculation, E0 or new upper bound.
- Prespecified two-lane admission fails; stop without adapting compiler optimization, cap, coefficient, model, or candidate. B's controls do not replace A. A pretarget build failure is neither evidence against the physical trial nor a successful energy calculation.

## Reproducible frozen receipts

Concatenate the three ordered parts:

```sh
cat evidence.tar.gz.part00 evidence.tar.gz.part01 evidence.tar.gz.part02 > evidence.tar.gz
sha256sum evidence.tar.gz
tar -tzf evidence.tar.gz
```

Combined bytes 184857, SHA256 6515c52cea4c1d9046aecec6322df0a7b313685b97c23cdb151b6a05ce3cf6a3. Per-part SHA256:

- 00 720b67223319ae59a493fc73a9c8f0b2ac523ed639a721d7cfa433e96e8b4c2f
- 01 4c2ed3a9b06162af4f62132a882206230c7fdab7ad23dde25b40a3ccf5ad605f
- 02 0783e394068d84e5e0ee6ea308f25502d94c7f75a46339e5808844dba79abc57

The archive contains both exact source trees and final source reviews, root generic source/prelock, fixed design, signed control and compile logs, all exact B generic receipts and binary (not needed for recompilation), and toolchain pins. It excludes donor q and target outputs. Extract, then `(cd A && sha256sum -c GENERIC-FINAL.sha256)` and `(cd B && sha256sum -c GENERIC-FINAL.sha256)` to verify. Do not run the target from this checkpoint. 
