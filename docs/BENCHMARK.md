# Validated benchmark

## Environment

- Host: Apple M4, 24 GiB RAM
- OS: macOS 26.5.1
- Python: 3.11 in the isolated `tphot-fast` Conda environment
- CFITSIO: 4.6.4
- Compiler flags: `-O2` for both baseline and fast binaries

The baseline executable was built from the same source tree and toolchain
immediately before the C++ fast-path modifications, then retained separately.

## Workload

- Preserved 200 x 200 PACS-green tile
- 630 source templates
- COO fitting mode
- `cellmask=true`
- `fitbackground=false`
- template threshold `0`
- LU solver
- covariance export disabled
- clipping disabled
- one fitter process

The input data are project data and are not distributed in this repository.

## Timing

| Build | Real | User | System |
|---|---:|---:|---:|
| Baseline | 243.41 s | 72.27 s | 168.12 s |
| TPHOT-Fast | 13.16 s | 11.92 s | 0.15 s |

Wall-clock speedup: **18.50x**.

Fast-run cache statistics:

- 630 templates loaded from disk
- 6,957,033 template-cache hits
- 89,339 source-pair matrix elements computed
- 6,682,074 source-pair matrix-cache hits
- 26.60 MiB decoded template cache

## Correctness

The complete output catalog and cell file were byte-for-byte identical between
the baseline and optimized executables.

- Catalog SHA-256:
  `44e9be945f51db6b8361e305a9d24ee80931a6706dac4f6e4a548f70737ca56d`
- Cell SHA-256:
  `c282c0d08ed1703252ed456fafae8aff33c09053b43f0acf7877afcf732c53c8`

These results demonstrate equivalence for this configuration, not every
possible T-PHOT option. The guarded fast paths fall back to the original
calculation outside their validated mathematical conditions.

The repository's bundled upstream `test/test.param` workflow was also executed
from a clean copied working directory after the portable release build. It
completed the cutout, convolution, fit, diagnostics, dance, plotting and
archive stages; its archived catalog and cell files were byte-for-byte
identical to the corresponding files in `test/output_check`.
