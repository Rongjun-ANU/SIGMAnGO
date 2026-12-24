# Local recipes

Run these commands with the [installed CLI](installation.md). Use absolute,
unlinked directories. Set SIGMANGO_WORKSPACE to a private root with ngist/
and cubes/v3tk/ and SIGMANGO_RESOURCES to your authorised resource tree.
Each build needs a fresh identifier. A plan reads files and checks names
and CONFIG. Exit 1 lists blocked inputs. Exit 2 indicates a command or
execution error. No command resumes a partial run.

## One galaxy

For IC3392 put CONFIG, IC3392_spatial_binning_maps.fits,
IC3392_gas_BIN_maps.fits and IC3392_CONTcube.fits under
ngist/v3tk_v7.6.8_7000/IC3392/. Supply new_redshifts.txt (dimensionless z).
Use observed Hα in 10⁻²⁰ erg s⁻¹ cm⁻², velocity in km/s and fitted continuum
in the same flux units per Å with spectral WCS and explicit BUNIT.

```sh
sigmango plan IC3392 --band 7000 --variant regular --module ew --build ew01 --json
sigmango build IC3392 --band 7000 --variant regular --module ew --build ew01
m="$SIGMANGO_WORKSPACE/work/builds/ew01/v3tk_v7.6.8_7000_SIGMAnGO/IC3392/manifest.json"
sigmango inspect "$m" --module ew
sigmango validate "$m" --module ew
```

Expect IC3392_ew.fits beside the manifest. EW 0.6 stores the continuum
density CONT_HA_MEAN and the pair EW_HA and EW_HA_ERR in Å. The error
uses HA6562_FLUX_ERR once per bin and holds the fitted continuum fixed.
A missing line error leaves EW_HA_ERR as NaN. The reader restores
CONT_HA_NPIX in samples per bin. Keep the nGIST gas and spatial maps
for exact observed flux recovery. Fix any alias conflict before
retrying. Plan lists proposed release destinations. Build writes only
private files and prints the manifest path.

## Refit stellar mass and use the regular run for nebular maps and EW

```sh
sigmango plan IC3392 --band 7000 --variant SFH16 --module stellar --build refit01
sigmango plan IC3392 --band 7000 --variant regular --module nebular --module ew --build lines01
```

With approved inputs and dependencies, replace plan with build in each
command. The IC3392_SFH16 folder supplies CONFIG, LOGFILE, SFH maps and
weights. Match the ordinary CONFIG and spatial BINID, observed cube with
DATA flux density per Å and STAT variance, LSFs, templates, photometry
and inclination in degrees. Supply the matching SFH Monte Carlo weights
when available to include M/L uncertainties.
The nebular calculation adds the native mask, inclination, lookup and grids to the ordinary
inputs above. Expect IC3392_SFH16_stellar.fits (`LOG_MSTAR` in dex relative to a solar mass)
and IC3392_nebular.fits plus IC3392_ew.fits under their respective build IDs.
Validate each module against its own manifest. If binning or weights disagree,
recover the matching run. Never substitute the gas BIN_ID.

Use `--band 8900` for the regular 8900 Å configuration. Run `plan` for
one base cube at a time. Use `--keyword` for an exact suffix.

## Combined cube

```sh
sigmango plan NGC4567_8 --band 7000 --variant regular --module ew --build pair01
```

Use the same EW inputs and units with the shared NGC4567_8 prefix.
If the combined z is absent, supply both member redshifts for their mean.
After build, validate NGC4567_8_ew.fits via the pair manifest and check
the common grid against spatial binning. Recover missing member rows before
retrying. Member integration requires an aligned photometric segmentation.
Keep both members on that grid. The single-galaxy aperture below does
not separate the pair.

## One integrated aperture

For the regular IC3392 nebular manifest above, run this from Python with
`manifest` set to its path. The saved HII record in manifest.json contains
the six-line sum, quadrature error and fitted results. It produces no
additional FITS file.

```python
from sigmango import read_fresh
nebular = read_fresh(manifest, "nebular")
a = nebular.metadata["integrated"]["HII"]
if a["status"] != "ready" or not 0 < a["bins"] <= a["pixels"]:
    raise ValueError("Check common positive flux and error support")
flux, error = a["raw"]
print(list(zip(nebular.metadata["model_inputs"]["lines"], flux, error, strict=True)))
```

Both rows use 10⁻²⁰ erg s⁻¹ cm⁻². The recipe corrects the summed spectrum
once. Each selected spaxel contributes once. The formal error treats
spaxels as independent, including those that share a bin.
Check each model's validity and fit flags separately. For empty support
check the selection and missing lines before interpreting a result.

## Stand-alone export

Set `ARCHIVE_BUILD` to the identifier of an existing ARCHIVE-1 conversion
with matching native bins.
The export retains the stored units and celestial WCS.

```sh
sigmango export IC3392 --band 7000 --variant SFH16 --build "$ARCHIVE_BUILD" \
  --region HII --field SFR_HA --output "$PWD/IC3392_HII.fits"
```

Check PRIMARY, HII, BINID and SFR_HA in order. The SFR in solar masses
per year must be NaN outside HII. Restore digest-matched upstream files
for missing bins or choose a fresh filename if the export exists.
