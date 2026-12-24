# Contributing to SIGMAnGO

Rongjun Huang is the software author and lead maintainer for v0.1.

## How to contribute

For a bug report, include the SIGMAnGO version, the module, the input
configuration and the result you expected. A small synthetic example
helps others reproduce the problem. Keep private survey data and
identifying paths out of public reports.

For a change to a scientific calculation, describe the method, units,
selection criteria and treatment of uncertainties. Include a test with
an independently known result and explain any effect on existing products.

## Reviewing changes

Rongjun Huang reviews changes and approves releases. Include a regression
test for a bug and a small worked example for a new feature. Keep
comparisons using restricted observations private. Report the input
configuration and the numerical differences in a form others can check.

| Change | What to check |
| --- | --- |
| New nGIST version or configuration | Identify the exact upstream version and CONFIG settings. Check filenames, line identifiers, flux units, spectral sampling, spatial and bin maps, masks and error columns. Test a synthetic example and compare paired runs with the same inputs before extending the supported configurations. |
| Scientific recipe | Give the reference, equation, units, valid range and treatment of missing measurements and uncertainties. Test a known answer and the boundaries. Compare with the previous recipe on the same inputs and update the methods and worked examples. |
| Dependency or model grid | Record the old and new versions, check the licence and installation requirements, then repeat the affected reference calculations and both platform tests. Review any source or grid differences before changing a recorded checksum. |
| FITS schema or reader | Describe each affected HDU, unit, mask, flag and manifest field. Update the dictionary and test reading a previous product as well as writing and reading the new schema. |

If a change affects existing results, **name the issue owner, provide a
reference comparison and write a migration note** before merging. Record
which versions, modules and measurements are affected, how many results
changed, the size of the differences and whether users should rerun any
step. Explain how to reproduce the earlier result. Summarise the impact
in the release notes.

### Deprecating a schema or interface

Announce the affected identifiers, replacement and intended removal
version in the release notes and documentation. Retain the previous
reader or alias during the transition and test it against the earlier
meaning. Remove support only after a separate compatibility review.
An unsupported schema must give a clear error. Preserve the original
FITS files and matching manifests. Use a new build directory for any
recalculation.

## Running the automated checks

From a checkout of the public repository, run the same command as
GitHub Actions with CPython 3.13.

```sh
python3.13 -I ci/check.py
```

The command creates temporary environments, builds a source archive
and a wheel, and runs the synthetic Hα example with the base installation.
It then installs the stellar, plasma and grids extras and tests the
checkout and the installed wheel separately. It needs access to the
Python packages, including the pyqz source archive and its build tools.
All test spectra are synthetic. No survey files or credentials are needed.

The workflow checks pull requests into `main`, pushes to `main` and
version tags beginning with `v`. A maintainer can also run it manually.
For a version tag the CLI must report the matching package version.
Review both platforms before releasing. Publication is a separate step.

## How we assign credit

Future releases may include additional software authors. Substantial
contributions to the design, implementation, scientific methods or
validation of SIGMAnGO can qualify for co-authorship. The lead maintainer
and contributors agree on names and roles before each release. Each
released version retains its original author list.

We acknowledge other contributions, including testing, documentation
and scientific feedback, with the contributors' agreement. We credit
the MAUVE collaboration and cite the software, data and published
methods used by SIGMAnGO separately.

## Versioning

Use `MAJOR.MINOR.PATCH` for the Python package and prefix the corresponding
Git tag with `v`. The first release pairs `0.1.0` with `v0.1.0`.
Use patch releases for fixes and minor releases for new features. Document
any changes that affect scientific results or require users to migrate.

Version the FITS schemas independently. Record the schema for each
module in the release notes and update the FITS dictionary when a
layout changes.

## Release citations

For each tagged GitHub release, check that the authors agree across
`CITATION.cff`, `pyproject.toml` and the README. Set the software name,
version, release date and GitHub release URL in `CITATION.cff` for that
tag. Verify the URL after publication. Preserve the name and author list
of each earlier release if the project name or contributors change.

Update the maintainer list when responsibility for the package changes.
