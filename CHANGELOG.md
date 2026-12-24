# Changes

## v0.1.0 · 24 December 2026

SIGMAnGO derives stellar and ionised gas properties from nGIST
outputs. The initial release targets the MAUVE 7000 and 8900 Å
configurations and the 7000 Å SFH16 stellar refit.

### Measurements

- `stellar` calculates R-band mass-to-light ratios, stellar masses
  and stellar mass surface densities.
- `nebular` derives attenuation, BPT classifications, Hα star formation
  rates, gas abundances, plasma diagnostics and photoionisation fits.
  The manifest includes measurements from summed emission-line fluxes.
- `ew` measures rest-frame Hα equivalent width with the continuum
  held fixed for the line-flux uncertainty.

### Files and compatibility

The native FITS schemas are stellar 0.2, nebular 0.58 and EW 0.6.
Use the [FITS dictionary](docs/native-dictionary.md) to check the
available images and quality flags. Keep each product with its manifest.
The reader accepts earlier `gas` and `ewha` selectors and filenames.
New maps use `_nebular.fits` and `_ew.fits`.

### Before analysing a new sample

The MAUVE defaults include a distance of 16.5 Mpc. Check the input
conventions, calibration ranges and masks in the
[methods guide](docs/methods.md). In particular, use `BALMER` to
identify assumed zero attenuation and `SFR_UPPER` to distinguish
upper-limit proxies. Aperture errors assume independent spaxels,
including those that share a fit.

### Installation and data

The [GitHub release](https://github.com/Rongjun-ANU/SIGMAnGO/releases/tag/v0.1.0)
includes a Python wheel, a source archive and checksums. Use CPython 3.13.
We verified installation on macOS arm64 and on Debian 13 Linux x86-64
under QEMU emulation.

The synthetic Hα example runs without survey data. External analysis
files are [available by request](docs/installation.md#local-resources-and-permissions),
subject to survey access rules and third-party permissions.
