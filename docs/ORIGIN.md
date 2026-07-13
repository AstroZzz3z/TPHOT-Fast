# Upstream origin and provenance

TPHOT-Fast is derived from the public T-PHOT source developed by Emiliano
Merlin and collaborators.

## Source baseline

- Project: T-PHOT public version
- Upstream repository: <https://gitlab.com/EMerlin/t-phot-v2.0>
- Baseline commit: `d8ed4678f6c19547353653b969f64fac89ddce78`
- Baseline commit subject: `v2.1`
- Baseline commit author: Emiliano Merlin
- Baseline commit date: 2019-10-01

The upstream commit history is intentionally retained in this Git repository.
The Git remote named `upstream` points to the original GitLab project, while
`origin` points to the TPHOT-Fast GitHub fork.

## Scientific references

1. Merlin, E. et al. 2015, *T-PHOT: A new code for PSF-matched, prior-based,
   multiwavelength extragalactic deconfusion photometry*,
   <https://arxiv.org/abs/1505.02516>.
2. Merlin, E. et al. 2016, *T-PHOT version 2.0: improved algorithms for
   background subtraction, local convolution, kernel registration, and new
   options*, <https://arxiv.org/abs/1609.00146>.

Users should cite the appropriate original T-PHOT papers for scientific use and
identify TPHOT-Fast as an unofficial optimized fork when reporting the software
configuration.

## License and responsibility

The original source is licensed under GNU GPL v3; the complete license text is
retained in `COPYING`. TPHOT-Fast remains under GPL v3 and preserves upstream
copyright notices.

The performance changes, Python 3 porting adjustments, build changes and
documentation in this fork are modifications of the upstream project. The
original T-PHOT authors have not reviewed or endorsed these modifications and
are not responsible for their behavior.

## Python 3 port

The upstream code was written for the Python 2 ecosystem. TPHOT-Fast carries a
repository-wide Python 3 port covering Python 3 function-style output,
exception construction, interactive input, dictionary membership, iterator
behavior, string/token handling and replacements for removed timing APIs. The
current release is built and tested with Python 3.11 and does not claim Python
2 compatibility.
