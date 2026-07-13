# Optimization design

## Baseline bottleneck

For templates `T_i`, image uncertainty `sigma`, and fitted image pixels `p`,
T-PHOT constructs a normal-equation matrix containing terms of the form

```text
A_ij = sum_p T_i(p) T_j(p) / sigma(p)^2
```

The upstream COO implementation reopened and reread template FITS thumbnails
inside nested cell and source-pair loops. The same immutable template could be
read many thousands of times, and the same `A_ij` term could be recomputed in
many overlapping cells.

The validated baseline spent 168.12 of 243.41 wall-clock seconds in system
work, consistent with repeated file open/read/close and CFITSIO processing.

## Template cache

`load_template_pixels` keys templates by their complete file path and stores the
decoded double-precision pixel array for the life of one fitter process.

- Cache growth is proportional to the number and dimensions of unique
  templates, not the number of template accesses.
- Cache entries remain pointer-stable because they are stored in `std::map`.
- Setting `TPHOT_FAST_CACHE=0` restores per-access FITS reads.
- Cache statistics are printed when the fitter exits normally.

The benchmark loaded 630 templates (26.60 MiB) from disk once and served
6,957,033 later accesses from memory.

## Matrix-pair cache and exactness guard

The raw weighted dot product is cached before any flux-prior diagonal term is
added. A source pair is eligible only when all of the following hold:

- template caching is enabled;
- `cellmask` is enabled;
- no background parameter is fitted;
- the template threshold is zero at T-PHOT's numerical tolerance;
- both templates contain only zero or mask-significant nonnegative pixels;
- both matrix entries represent real sources, not background templates.

Under these conditions, every pixel with a nonzero pair product is necessarily
included by the cell mask, so the weighted dot product is independent of which
other sources happen to share the cell. If any condition fails, the pair is
recomputed with the original pixel loop.

The cache is cleared if the template directory, RMS array, image width or image
height changes within a process. Set `TPHOT_FAST_MATRIX_CACHE=0` to disable it.

## Partial covariance

Upstream LU code obtains the complete inverse by solving once for every column
of the identity matrix. A normal COO cell usually retains only its first,
central source, whose reported uncertainty needs only `(A^-1)[1,1]`.

TPHOT-Fast solves only the first inverse column when all of these conditions
hold:

- covariance export is disabled;
- clipping is disabled;
- background fitting is disabled;
- the run is not converted to a single global cell;
- exactly one retained source is present and it is the first source.

All other cases compute the complete covariance as upstream did. Set
`TPHOT_FAST_PARTIAL_COVAR=0` to force full covariance.

## Memory scaling

Template-cache memory is

```text
M_templates = 8 * sum_i(width_i * height_i) bytes
```

The source-pair cache stores only pairs encountered during fitting, but its
worst-case count for `N` mutually overlapping sources is

```text
N_pairs = N * (N + 1) / 2
```

For 4,000 mutually overlapping sources this is 8,002,000 entries. The raw
double values require about 64 MiB, but the current `std::map` representation
has substantial node and allocator overhead and can occupy several hundred
MiB. This is manageable on a high-memory server, but a future dense triangular
array would be preferable for a single extremely crowded cell.

Each tile process has independent caches, so multiply the per-process peak by
the number of simultaneous workers when planning a server run.

## Current scope

This release does not yet replace Numerical Recipes LU with LAPACK/Cholesky and
does not include GPU/CUDA code. For the validated PACS workload, eliminating
repeated I/O and matrix assembly provided the dominant gain before solver
replacement was necessary.
