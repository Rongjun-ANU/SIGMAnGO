# SIGMAnGO

**Stellar and Ionised Gas properties from the MAUVE-MUSE Analysis of nGIST Outputs**

SIGMAnGO is a Python package for deriving spatially resolved stellar and
ionised gas properties from the outputs of the nGIST spectral fitting
pipeline. Rongjun Huang developed SIGMAnGO for the MAUVE survey using
VLT/MUSE observations of nearby galaxies.

Three modules produce [FITS maps](docs/native-dictionary.md) on the
spatial grid of the input observations.

- `stellar` derives stellar masses, mass surface densities and R-band
  mass-to-light ratios.
- `nebular` derives star formation rates, dust attenuation, emission-line
  diagnostics, chemical abundances, electron densities and temperatures.
- `ew` measures rest-frame equivalent widths. The first release covers
  Hα only.

The package also reports [integrated measurements](docs/recipes.md#one-integrated-aperture)
from emission-line fluxes summed within selected apertures. The
[scientific methods and references](docs/methods.md) explain how to
interpret the maps, select measurements and report uncertainties.

**Current scope.** We have tested the v0.1 calculations with MAUVE's
nGIST 7.6.8 configurations for the 7000 and 8900 Å runs and the separate
7000 Å stellar refit (SFH16). The current workflow expects MAUVE's
[run identifiers and filenames](src/sigmango/surveys/mauve.py) and
ancillary tables. The stellar and nebular calculations both
[assume a distance of 16.5 Mpc](src/sigmango/config.py). Check these
assumptions before applying the package to another sample.

**Long-term goal.** We aim to make SIGMAnGO a general-purpose package for
analysing integral field unit (IFU) observations of nearby galaxies. Our
first priority beyond MAUVE is to support VLT/MUSE data processed with
nGIST across all surveys and individual observing programmes.

## First release

Download [SIGMAnGO v0.1.0](https://github.com/Rongjun-ANU/SIGMAnGO/releases/tag/v0.1.0)
from GitHub Releases. The [installation guide](docs/installation.md#release-files)
explains how to verify the checksums and install the wheel or source
archive. Run `sigmango --version` to check the installed version.

## System requirements

SIGMAnGO v0.1 uses CPython 3.13. We verified the
[installation](docs/installation.md#target-platforms) on Apple Silicon
macOS and on Debian 13 Linux x86-64 under QEMU emulation.

## Quick start

From this directory in a Python 3.13 environment, install the package
and run the three-pixel example in a fresh directory.

```sh
python -m pip install .
python -m pip check
python -m sigmango.synthetic_run demo
```

The example prints a manifest path. The expected rest-frame Hα equivalent
widths are 2, 2 and 5 Å. Their line-flux uncertainties are 0.5, 0.5 and 1 Å
with the continuum held fixed. To inspect the result, run

```sh
m=demo/work/builds/demo/v3tk_v7.6.8_7000_SIGMAnGO/IC0000/manifest.json
sigmango validate "$m" --module ew
sigmango inspect "$m" --module ew
```

Use the [installation guide](docs/installation.md) to select dependencies
and set up your resources. The [worked examples](docs/recipes.md) cover
individual runs, a stellar refit and emission-line measurements from
summed spectra. See [troubleshooting](docs/troubleshooting.md) if a check
fails.

## Tests

To run the core synthetic tests, install the stellar extra and pytest
from the repository root. Tests that need the optional model packages
are skipped when those packages are absent.

```sh
python -m pip install '.[stellar]' pytest
python -m pytest -q
```

For the [full automated checks](CONTRIBUTING.md#running-the-automated-checks),
run `python3.13 -I ci/check.py`. This follows the [GitHub workflow](.github/workflows/tests.yml)
and exercises the base installation, all three extras and the installed
wheel without survey files.

## Authorship and acknowledgements

**Rongjun Huang** is the sole software author and lead maintainer of
SIGMAnGO v0.1. Future releases may include additional authors based on
their [contributions to the software](CONTRIBUTING.md#how-we-assign-credit).

We thank the MAUVE collaboration for the observations used to develop
and validate SIGMAnGO.

## How to cite SIGMAnGO

Please cite the version you used. Run `sigmango --version` to check it.
Use the [citation file](CITATION.cff) from the corresponding GitHub
release tag. Include the authors, release year, software name, version
and the URL of that release. For an unreleased build, record the commit
and any local changes.

Please also cite the observations, nGIST, other software and scientific
methods used in your analysis. For the photoionisation results, credit
the models you used.

- [pyqz](https://github.com/fpavogt/pyqz) by F. P. A. Vogt and
  [Dopita et al. (2013)](https://arxiv.org/abs/1307.5950)
- [NebulaBayes](https://github.com/ADThomas-astro/NebulaBayes) by
  A. D. Thomas and [Thomas et al. (2018)](https://arxiv.org/abs/1803.00740)

See the [methods guide](docs/methods.md#photoionisation-models) for
the estimators, input grids and additional references.

## Data and resource availability

The v0.1 release includes the software, documentation and synthetic
examples. Install the [Python dependencies](docs/installation.md) separately.
You can run the synthetic Hα example without MAUVE data.

The [external files](docs/installation.md#local-resources-and-permissions)
used in the MAUVE analysis are **available by request** from
[Rongjun Huang](https://github.com/Rongjun-ANU), subject to survey access
rules and third-party permissions. Please specify the SIGMAnGO version,
module and files you need. For resources distributed directly by their
providers, we can supply the source, version and preparation instructions.

## Licence

The original SIGMAnGO code is licensed under the
[BSD 3-Clause licence](LICENSE) (`BSD-3-Clause`).
[Third-party software and data](THIRD_PARTY.md) retain their own terms.
The photoionisation adapters use separately installed copies of pyqz
and NebulaBayes. Cite the models and papers for the results you use.
