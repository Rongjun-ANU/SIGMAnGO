# Third-party software and data

The [BSD 3-Clause licence](LICENSE) covers the original SIGMAnGO code.
The software and resources below retain their own terms.

## Photoionisation models

Install the model packages separately. SIGMAnGO checks the installed
files against their expected versions and hashes. It applies compatibility
changes to temporary copies and calls the upstream solvers. The installed
files stay intact. The SIGMAnGO archives include the adapters and these
notices. They exclude the upstream packages, adapted copies and grids.

- **[pyqz](https://github.com/fpavogt/pyqz)** by F. P. A. Vogt implements
  the method of [Dopita et al. (2013)](https://arxiv.org/abs/1307.5950).
  SIGMAnGO calls `get_global_qz` and `interp_qz` from
  [pyqz 0.8.4.0](https://pypi.org/project/pyqz/0.8.4.0/).
  The adapter handles Python 3 syntax, imports, NumPy calls and contour
  extraction. The source files credit F. P. A. Vogt, copyright 2014–2016
  for `pyqz.py` and 2014–2017 for `pyqz_tools.py`. The core module
  specifies [GNU GPL version 3](LICENSES/pyqz.txt) or later.
- **[NebulaBayes](https://github.com/ADThomas-astro/NebulaBayes)** by
  Adam D. Thomas is described by
  [Thomas et al. (2018)](https://arxiv.org/abs/1803.00740).
  SIGMAnGO calls `NB_Model` from
  [NebulaBayes 0.9.9](https://pypi.org/project/NebulaBayes/0.9.9/).
  The adapter handles logging, numerical integration and NumPy calls.
  The [MIT notice](LICENSES/NebulaBayes.txt) credits Adam D. Thomas,
  copyright 2017.

## Separately supplied dependencies and resources

The pinned [pPXF 9.4.2](https://pypi.org/project/ppxf/9.4.2/) and
[CapFit 2.6.6](https://pypi.org/project/capfit/2.6.6/) licences limit
use to non-commercial purposes and prohibit redistribution of their code.
Install them separately for the stellar calculation.

[PyNeb](https://pypi.org/project/pyneb/1.1.30/) supplies its own licence
and attribution instructions. Check the terms for the atomic data,
stellar templates, photometry, model grids and observations you use.
SIGMAnGO grants no rights to redistribute those resources.

External analysis files are available by request from
[Rongjun Huang](https://github.com/Rongjun-ANU), subject to survey access
rules and third-party permissions. For provider-managed resources, ask
for the source, version and preparation instructions.
