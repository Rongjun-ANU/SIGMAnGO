# Install SIGMAnGO

## Target platforms

Use CPython 3.13 with SIGMAnGO `0.1.0`.

| Operating system | Architecture | Verification |
| --- | --- | --- |
| macOS | Apple Silicon (arm64) | Tested with CPython 3.13.3 |
| Debian 13 Linux | x86-64 | Tested with CPython 3.13.18 and glibc 2.41 under QEMU full-system emulation |

Check the interpreter and architecture in the environment you intend to use.

```sh
python3.13 -c 'import platform as p; print(p.python_implementation(), p.python_version(), p.system(), p.machine())'
```

## Release files

Download these three files from [SIGMAnGO v0.1.0](https://github.com/Rongjun-ANU/SIGMAnGO/releases/tag/v0.1.0).

- `sigmango-0.1.0-py3-none-any.whl` for installation with pip
- `sigmango-0.1.0.tar.gz` for building from source
- `SHA256SUMS` with the SHA-256 digest of each file above

From the download directory, run `shasum -a 256 -c SHA256SUMS` on macOS
or `sha256sum -c SHA256SUMS` on Linux. Check that both files pass before
installing. Use the wheel for a standard installation or unpack the
`sigmango-0.1.0.tar.gz` archive for an editable installation.

## Install from source or a wheel

Start in the unpacked source archive, set VIRTUAL_ENV_ROOT to an
unused absolute path outside the source and create a new environment.

```sh
python3.13 -m venv "$VIRTUAL_ENV_ROOT/sigmango-source"
. "$VIRTUAL_ENV_ROOT/sigmango-source/bin/activate"
python -m pip install -e .
python -m pip check
sigmango --version
sigmango --help
example="$PWD/examples/synthetic_run.py"
cd "$VIRTUAL_ENV_ROOT"
python "$example" synthetic
```

For a wheel, set DIST to the directory containing the local file and
use a separate fresh environment.
For offline installation, set `PIP_NO_INDEX=1` and point `PIP_FIND_LINKS`
to a directory with dependencies for your Python version and platform.
For editable installs, include the pinned build backend and its editable
installation helper.

```sh
python3.13 -m venv "$VIRTUAL_ENV_ROOT/sigmango-wheel"
. "$VIRTUAL_ENV_ROOT/sigmango-wheel/bin/activate"
python -m pip install "$DIST/sigmango-0.1.0-py3-none-any.whl"
python -m pip check
cd "$VIRTUAL_ENV_ROOT"
python -m sigmango.synthetic_run wheel-demo
```

Both commands create a new artificial IC0000 workspace and print the
manifest path. The two pixels in bin 0 share mean observed Hα flux 4.
Bin 5 has flux 10. A flat continuum of 2 per Å in the same scaled units
gives **2, 2, 5 Å**, with **30, 30, 15** sample counts.
The line errors of 1 and 2 give
**0.5, 0.5, 1 Å** in EW_HA_ERR with the continuum held fixed.
The example recovers the flux from both input maps. Expect one
`IC0000_ew.fits` beside `manifest.json`. Timestamps and checksums can
differ between builds.

The `ew` module measures Hα only in v0.1. Use `--module ew` for new
builds and for reading earlier `*_ewha.fits` files with their original
manifests. The previous selector `ewha` still works. New builds always
use `ew` for the filename suffix, FITS MODULE and manifest keys.
For the separate ARCHIVE-1 reader, `galaxy.ew` and `galaxy.ewha`
expose the same archived fields under their original image names.

```sh
m=wheel-demo/work/builds/demo/v3tk_v7.6.8_7000_SIGMAnGO/IC0000/manifest.json
sigmango validate "$m" --module ew
sigmango inspect "$m" --module ew
python -c 'from importlib.resources import files; print(files("sigmango").joinpath("native-dictionary.md").read_text())'
```

## Python API

The import graph starts with Galaxy, FITS I/O, survey selection and
workflow planning. They import NumPy 2.2.6, Astropy 7.0.2 and PyYAML 6.0.2.
PyNeb runs inside the plasma calculation. Stellar templates use SciPy
and pPXF, photometry uses speclite and grid solvers load separately.
The base also runs continuum EW. No survey path or model is needed to import.
The wheel includes the product and integrated measurement schemas. Settings
are Python defaults in sigmango.config. Each real fit supplies its own CONFIG.

```python
from sigmango import Galaxy, Layout, Run, RunPlan, plan_run, build_run
from sigmango import load_schema, read_fresh, export_region
from sigmango.config import StellarSettings, GasSettings
assert load_schema().version == "0.1"
```

See [recipes](recipes.md) for file selection, read_fresh and Galaxy.export.
Galaxy reads ARCHIVE-1. For plans from Python pass the resource directory
as the third argument of Layout.from_workspace. For calculations install
the appropriate extras from the unpacked source archive using
`python -m pip install '.[stellar]'` or
`python -m pip install '.[plasma,grids]'` in a separate environment.
The `nebular` module needs both plasma and grids. For all three modules from a local wheel
run the following in a fresh environment.

```sh
wheel="$DIST/sigmango-0.1.0-py3-none-any.whl"
python -m pip install "${wheel}[stellar,plasma,grids]"
python -m pip check
```

The `grids` extra includes [pyqz 0.8.4.0](https://pypi.org/project/pyqz/0.8.4.0/#files).
PyPI supplies this version as a source archive. For an offline build,
include the archive and its build tools (`setuptools` and `wheel`) in
the local dependency directory. A download restricted to binary wheels
will miss pyqz.

The base environment runs the synthetic EW example. The scientific
extras still require the relevant authorised inputs listed below.
The [native dictionary](native-dictionary.md) is included in the source
archive and wheel. Check the module schema in each file. The
[methods guide](methods.md) covers calibration choices, uncertainties
and references for the three modules.

## Explicit input and output paths

The Python API accepts separate roots. Each path below is supplied
by the caller. The nGIST root contains the run branches, the cube
root contains the original cubes, and the resource root holds the
selected tables, library and grids. Keep output roots separate from
each other, the inputs and the installed code. The build writes under
the work root. It leaves the products root untouched.

```python
from pathlib import Path
from sigmango import Layout, Run, build_run, read_fresh

def build_ew(ngist, cubes, resources, products, work, build_id):
    layout = Layout.from_parents(
        Run("IC3392", "7000"), ngist=Path(ngist), cubes=Path(cubes),
        resources=Path(resources), products=Path(products), work=Path(work),
    )
    manifest = build_run(layout, build_id, ["ew"])
    return read_fresh(manifest, "ew")
```

Use a new build identifier each time. For the separate 7000 Å SFH16
fit select `Run("IC3392", "7000", "SFH16")` and `["stellar"]`.
Select `["nebular"]` with the regular run. CONFIG and the branch and
filename conventions still apply. The workspace does not need to be
mounted on a particular service.

## Nebular products and earlier gas files

Use `--module nebular` or `["nebular"]` for emission-line diagnostics.
The input is the original nGIST gas BIN map. A new IC3392 build writes
`IC3392_nebular.fits` with `MODULE = 'nebular'` and `SCHEMAV = '0.58'`.
Use `read_fresh(manifest, "nebular")` for this product and for earlier
`*_gas.fits` files through 0.57. Keep the filename and manifest together.
Older scripts can still select `gas`. New manifests use `products.nebular`
and `provenance.settings.nebular`. The ARCHIVE-1 reader exposes the same
archived fields through `galaxy.nebular` and `galaxy.gas`.
The nGIST GAS section, input filenames, `GasSettings` and physical fields
such as `GAS_E_BV` retain their names.

## Local resources and permissions

The v0.1 release includes synthetic examples. The external files used
in the MAUVE analysis are **available by request** from
[Rongjun Huang](https://github.com/Rongjun-ANU), subject to survey access
rules and third-party permissions. Please specify the SIGMAnGO version,
module and files you need. For resources supplied directly by their
providers, we can give you the source, version and preparation instructions.

The original SIGMAnGO code uses the BSD 3-Clause licence. See `LICENSE`
and `THIRD_PARTY.md` in the source archive or the installed distribution's
`.dist-info/licenses/` directory. The adapters run temporary copies of
separately installed pyqz and NebulaBayes modules. The upstream packages,
survey data and model grids retain their own terms.

Use your nGIST CONFIG to identify the template library and line spread
functions. Keep the matching inputs together in `SIGMANGO_RESOURCES`.
See [worked examples](recipes.md) for the workspace layout and
[third-party notices](../THIRD_PARTY.md) for dependencies and licences.

| Resource | Purpose |
| --- | --- |
| `EMILES_baseFe_safe/`, `BaSTI+Chabrier.dat` | Stellar templates and photometry |
| `lsf_MILES`, `lsf_MUSE-WFM-MILES` | Line spread functions |
| `new_redshifts` and `new_redshifts.txt` | Matching redshift tables, dimensionless z |
| `MAUVE_Inclination.dat` | Galaxy inclinations in degrees |
| PyNeb [S II] density lookup and Peng2026 interpolation FITS | Nebular diagnostics |

If you have a trusted CSV inventory, set `INVENTORY` to its path and run

```sh
sigmango resources "$INVENTORY" --resources "$SIGMANGO_RESOURCES"
```

The check reads the `path`, `kind` and `sha256` columns. It checks entries
with the prefix `resources/` relative to the resource directory, skips the
PyNeb diagnostic image and rejects unlisted E-MILES templates. Verify the
inventory itself with its provider first. Use `sigmango plan` to check
the inputs for a specific run. The build records the input hashes.
