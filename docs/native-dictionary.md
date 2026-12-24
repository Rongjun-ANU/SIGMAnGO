# Native FITS dictionary

These are the zero-based HDU positions in a complete FRESH-1 build.
Read images by EXTNAME. Omitted fields shift every later index. PRIMARY
has no data or EXTNAME. Its SCHEMAV identifies the module layout.
Each subsequent HDU is one 2D image on the input celestial grid.
Floating measurements and errors use NaN for missing values. Check an
error separately from its measurement. There is no integer scaling.
The FITS BITPIX values for uint8, int16, float32 and float64 are
8, 16, −32 and −64 respectively.

The header records the software and nGIST versions, UTC date, module,
cube, band and fit identifier. The companion manifest records the build,
inputs, settings, source digests, metadata fingerprints and file hashes.
Use the installation guide for a portable example.

## Stellar 0.2

Regular 7000 and 8900 Å fits and the separate 7000 Å SFH16 fit use
the same order. The latter uses the regular 7000 Å spatial bins and
its own SFH fit. The primary identifies the fit, library, IMF, R filter,
attenuation, distance, geometry and error sources. R flux and luminosity
are per contributing spaxel. Magnitudes use the AB system. Surface
densities include the inclination correction where available.

The MC column applies when at least two usable refits contribute to
the product. ML_R_ERR is half the 16th to 84th percentile span where
a bin has at least two samples. Check MLERR, MLNMC, EBVERR and the
per-bin counts. Propagation includes MUSE STAT and available attenuation
and mass-to-light errors at fixed distance and geometry. It excludes
population modelling systematics. Both columns include the primary.

| No MC | MC | EXTNAME | SECTION | dtype | BUNIT | PHYSUNIT | SCALE |
| ---: | ---: | --- | --- | --- | --- | --- | --- |
| 0 | 0 | PRIMARY | header | — | — | — | — |
| 1 | 1 | `FLUX_R_CORR` | measurement | float64 | `nanomaggies` | `nanomaggies` | `linear` |
| 2 | 2 | `FLUX_R_CORR_ERR` | measurement | float64 | `nanomaggies` | `nanomaggies` | `linear` |
| 3 | 3 | `ML_R` | measurement | float64 | `Msol/Lsol_R` | `Msol/Lsol_R` | `linear` |
| — | 4 | `ML_R_ERR` | measurement | float64 | `Msol/Lsol_R` | `Msol/Lsol_R` | `linear` |
| 4 | 5 | `LOG_MSTAR` | measurement | float64 | `log(Msol)` | `Msol` | `log10` |
| 5 | 6 | `LOG_MSTAR_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 6 | 7 | `LOG_SIGMA_MSTAR` | measurement | float64 | `log(Msol/kpc2)` | `Msol/kpc2` | `log10` |
| 7 | 8 | `LOG_SIGMA_MSTAR_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 8 | 9 | `MAG_R_OBS` | measurement | float64 | `mag_AB` | `mag_AB` | `magnitude` |
| 9 | 10 | `MAG_R_OBS_ERR` | measurement | float64 | `mag` | `mag` | `magnitude error` |
| 10 | 11 | `MAG_R_CORR` | measurement | float64 | `mag_AB` | `mag_AB` | `magnitude` |
| 11 | 12 | `MAG_R_CORR_ERR` | measurement | float64 | `mag` | `mag` | `magnitude error` |
| 12 | 13 | `L_R` | measurement | float64 | `Lsol_R` | `Lsol_R` | `linear` |
| 13 | 14 | `L_R_ERR` | measurement | float64 | `Lsol_R` | `Lsol_R` | `linear` |

## Hα equivalent width 0.6

The `ew` module measures Hα only in v0.1. New files use MODULE = 'ew'
and the name `<run_id>_ew.fits`. The reader also accepts the original
`ewha` products through EW 0.5 with their matching manifests.

Both regular fits use the observed line flux divided by the fitted
continuum. EW is in the rest frame and positive for emission. The
primary records the continuum window in vacuum, spectral convention
and redshift. EWERR = FLUX_ONLY means a fixed continuum. Finite EW
can survive a missing flux error. The manifest restores CONT_HA_NPIX.

| 7000 | 8900 | EXTNAME | SECTION | dtype | BUNIT | PHYSUNIT | SCALE |
| ---: | ---: | --- | --- | --- | --- | --- | --- |
| 0 | 0 | PRIMARY | header | — | — | — | — |
| 1 | 1 | `CONT_HA_MEAN` | measurement | float64 | `erg s-1 cm-2 Angstrom-1` | `erg s-1 cm-2 Angstrom-1` | `linear` |
| 2 | 2 | `EW_HA` | measurement | float64 | `Angstrom` | `Angstrom` | `linear` |
| 3 | 3 | `EW_HA_ERR` | measurement | float64 | `Angstrom` | `Angstrom` | `linear` |

## Nebular 0.58

The `nebular` module writes `<run_id>_nebular.fits` with MODULE = 'nebular'.
Use `read_fresh(manifest, "nebular")` for these and earlier `gas` products
through 0.57. Each file needs its matching manifest. The input nGIST
gas maps and the physical field names such as GAS_E_BV keep their names.

The two regular runs below have 12 and 16
complete flux and error pairs. They contain 117 and 133 HDUs
including PRIMARY. Reading a file with fewer covered lines requires
the actual manifest order. A missing member of the mandatory Hα, Hβ,
[O III] 5006, [N II] 6583 and [S II] 6716 and 6730 pairs stops the
two-diagram calculation. For an optional line, omit its flag and both
corrected images if either input HDU is missing or the line falls
outside the configured wavelength interval. Retain the images when
the pair exists but no spaxel yields a measurement.

The [N II] temperature needs both 5754 and 6548 in addition to the
mandatory inputs. K25 and the inferred [O III] temperature follow
that pair. O²⁺ needs [O III] 4958 as well. O⁺ needs all four red
[O II] lines. The total requires both ions. Neither wavelength branch
includes the measured [S III] 9069 pathway.

### Interpreting the quality block

- The four uint8 masks use 1 for true and 0 for false. BALMER separates
  measured decrements from assumed zero reddening. HII is scheme 2.
  HII+COMP is scheme 1, also called SF by the reader. SFR_UPPER selects
  finite Hα SFR outside HII. It specifies no confidence level.
- Each BPT code uses −1 for unknown or non-detection, 0 for unclassified
  and 1 for H II. The [N II] codes 2 and 3 denote composite and AGN.
  The [S II] codes 2 and 3 denote LINER and Seyfert.
- Each line flag records observed S/N ≥ CUT_SN as 1, a usable
  non-detection as 0 and an unusable pair as NaN. BALMER and C20 also
  require the flux threshold. The corrected flux error follows its flux.
- The joint C20 count is 0 for missing, 1 for a single diagnostic and
  2–4 for a joint fit. The weighted count is 0–6. Continuous fit
  statistics and the weighted scatter stay with their measurements.

### Interpreting the measurements

- GAS_E_BV and its error use the Balmer decrement. Inspect BALMER at
  zero. The primary gives the attenuation law, thresholds, geometry
  and Hα conversion. SFR errors require a measured decrement.
- Oxygen abundances use 12 + log₁₀(O/H). Ionic ratios are linear.
  Errors for D16 through PP04 propagate measurements. The C20 joint
  estimate uses refits and the weighted mean uses individual errors
  and the stored scatter. Read the calibration and final cuts separately.
- pyqz reports KDE estimates, NebulaBayes marginal modes and JY22
  posterior means. Their errors describe different distributions.
  pyqz error BUNIT is 1 and PHYSUNIT is dex. Its off-grid percentage
  and the two χ² images support optional cuts. The primary records
  the adopted grids, estimators and cuts. Use the manifest for statuses.
- NE_SII uses the bounded inversion. TE_NII is measured, and K25 and
  TE_OIII_FROM_NII_BR24 propagate the nitrogen temperature error.
  The BR24 ionic and total errors use shared line draws. Temperature,
  density bounds and transition identities appear in the primary.

| 7000 | 8900 | EXTNAME | SECTION | dtype | BUNIT | PHYSUNIT | SCALE |
| ---: | ---: | --- | --- | --- | --- | --- | --- |
| 0 | 0 | PRIMARY | header | — | — | — | — |
| 1 | 1 | `BALMER` | quality | uint8 | `1` | `1` | `boolean` |
| 2 | 2 | `NII_BPT` | quality | int16 | `1` | `1` | `code` |
| 3 | 3 | `SII_BPT` | quality | int16 | `1` | `1` | `code` |
| 4 | 4 | `HII` | quality | uint8 | `1` | `1` | `boolean` |
| 5 | 5 | `HII+COMP` | quality | uint8 | `1` | `1` | `boolean` |
| 6 | 6 | `SFR_UPPER` | quality | uint8 | `1` | `1` | `boolean` |
| 7 | 7 | `HB4861_FLAG` | quality | float32 | `1` | `1` | `code` |
| 8 | 8 | `OIII4958_FLAG` | quality | float32 | `1` | `1` | `code` |
| 9 | 9 | `OIII5006_FLAG` | quality | float32 | `1` | `1` | `code` |
| 10 | 10 | `NII5754_FLAG` | quality | float32 | `1` | `1` | `code` |
| 11 | 11 | `OI6300_FLAG` | quality | float32 | `1` | `1` | `code` |
| 12 | 12 | `SIII6312_FLAG` | quality | float32 | `1` | `1` | `code` |
| 13 | 13 | `OI6363_FLAG` | quality | float32 | `1` | `1` | `code` |
| 14 | 14 | `NII6548_FLAG` | quality | float32 | `1` | `1` | `code` |
| 15 | 15 | `HA6562_FLAG` | quality | float32 | `1` | `1` | `code` |
| 16 | 16 | `NII6583_FLAG` | quality | float32 | `1` | `1` | `code` |
| 17 | 17 | `SII6716_FLAG` | quality | float32 | `1` | `1` | `code` |
| 18 | 18 | `SII6730_FLAG` | quality | float32 | `1` | `1` | `code` |
| — | 19 | `OII7318_FLAG` | quality | float32 | `1` | `1` | `code` |
| — | 20 | `OII7319_FLAG` | quality | float32 | `1` | `1` | `code` |
| — | 21 | `OII7329_FLAG` | quality | float32 | `1` | `1` | `code` |
| — | 22 | `OII7330_FLAG` | quality | float32 | `1` | `1` | `code` |
| 19 | 23 | `COMBINED_C20_NMETHOD` | quality | int16 | `1` | `1` | `count` |
| 20 | 24 | `COMBINED_C20_WEIGHTED_NMETHOD` | quality | int16 | `1` | `1` | `count` |
| 21 | 25 | `GAS_E_BV` | measurement | float64 | `mag` | `mag` | `colour excess` |
| 22 | 26 | `GAS_E_BV_ERR` | measurement | float64 | `mag` | `mag` | `colour excess` |
| 23 | 27 | `HB4861_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 24 | 28 | `HB4861_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 25 | 29 | `OIII4958_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 26 | 30 | `OIII4958_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 27 | 31 | `OIII5006_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 28 | 32 | `OIII5006_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 29 | 33 | `NII5754_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 30 | 34 | `NII5754_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 31 | 35 | `OI6300_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 32 | 36 | `OI6300_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 33 | 37 | `SIII6312_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 34 | 38 | `SIII6312_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 35 | 39 | `OI6363_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 36 | 40 | `OI6363_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 37 | 41 | `NII6548_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 38 | 42 | `NII6548_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 39 | 43 | `HA6562_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 40 | 44 | `HA6562_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 41 | 45 | `NII6583_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 42 | 46 | `NII6583_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 43 | 47 | `SII6716_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 44 | 48 | `SII6716_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 45 | 49 | `SII6730_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 46 | 50 | `SII6730_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| — | 51 | `OII7318_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| — | 52 | `OII7318_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| — | 53 | `OII7319_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| — | 54 | `OII7319_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| — | 55 | `OII7329_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| — | 56 | `OII7329_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| — | 57 | `OII7330_FLUX_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| — | 58 | `OII7330_FLUX_ERR_CORR` | measurement | float64 | `1e-20 erg s-1 cm-2` | `1e-20 erg s-1 cm-2` | `linear` |
| 47 | 59 | `SFR_HA` | measurement | float64 | `M_sun/yr` | `M_sun/yr` | `linear` |
| 48 | 60 | `SFR_HA_ERR` | measurement | float64 | `M_sun/yr` | `M_sun/yr` | `linear` |
| 49 | 61 | `SIGMA_SFR` | measurement | float64 | `M_sun/yr/kpc2` | `M_sun/yr/kpc2` | `linear` |
| 50 | 62 | `SIGMA_SFR_ERR` | measurement | float64 | `M_sun/yr/kpc2` | `M_sun/yr/kpc2` | `linear` |
| 51 | 63 | `LOG_SIGMA_SFR` | measurement | float64 | `1` | `M_sun/yr/kpc2` | `log10` |
| 52 | 64 | `LOG_SIGMA_SFR_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 53 | 65 | `O_H_D16` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 54 | 66 | `O_H_D16_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 55 | 67 | `O_H_PG16_SCAL` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 56 | 68 | `O_H_PG16_SCAL_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 57 | 69 | `O_H_N2S2_N06` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 58 | 70 | `O_H_N2S2_N06_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 59 | 71 | `O_H_O3N2_M13` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 60 | 72 | `O_H_O3N2_M13_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 61 | 73 | `O_H_N2_M13` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 62 | 74 | `O_H_N2_M13_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 63 | 75 | `O_H_O3N2_PP04` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 64 | 76 | `O_H_O3N2_PP04_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 65 | 77 | `O_H_N2_PP04` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 66 | 78 | `O_H_N2_PP04_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 67 | 79 | `O_H_O3N2_C20` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 68 | 80 | `O_H_O3N2_C20_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 69 | 81 | `O_H_O3S2_C20` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 70 | 82 | `O_H_O3S2_C20_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 71 | 83 | `O_H_RS32_C20` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 72 | 84 | `O_H_RS32_C20_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 73 | 85 | `O_H_R3_C20` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 74 | 86 | `O_H_R3_C20_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 75 | 87 | `O_H_N2_C20` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 76 | 88 | `O_H_N2_C20_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 77 | 89 | `O_H_S2_C20` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 78 | 90 | `O_H_S2_C20_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 79 | 91 | `O_H_COMBINED_C20` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 80 | 92 | `O_H_COMBINED_C20_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 81 | 93 | `O_H_COMBINED_C20_WEIGHTED` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 82 | 94 | `O_H_COMBINED_C20_WEIGHTED_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 83 | 95 | `COMBINED_C20_WEIGHTED_SCATTER` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 84 | 96 | `O_H_PYQZ` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 85 | 97 | `O_H_PYQZ_ERR` | measurement | float64 | `1` | `dex` | `log10 error` |
| 86 | 98 | `LOG_Q_PYQZ` | measurement | float64 | `1` | `cm/s` | `log10` |
| 87 | 99 | `LOG_Q_PYQZ_ERR` | measurement | float64 | `1` | `dex` | `log10 error` |
| 88 | 100 | `LOG_U_PYQZ` | measurement | float64 | `1` | `U` | `log10` |
| 89 | 101 | `LOG_U_PYQZ_ERR` | measurement | float64 | `1` | `dex` | `log10 error` |
| 90 | 102 | `PYQZ_OFFGRID` | measurement | float64 | `%` | `%` | `linear` |
| 91 | 103 | `O_H_NEBULABAYES` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 92 | 104 | `O_H_NEBULABAYES_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 93 | 105 | `LOG_Q_NEBULABAYES` | measurement | float64 | `1` | `cm/s` | `log10` |
| 94 | 106 | `LOG_Q_NEBULABAYES_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 95 | 107 | `LOG_U_NEBULABAYES` | measurement | float64 | `1` | `U` | `log10` |
| 96 | 108 | `LOG_U_NEBULABAYES_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 97 | 109 | `LOG_PK_NEBULABAYES` | measurement | float64 | `1` | `K cm-3` | `log10` |
| 98 | 110 | `LOG_PK_NEBULABAYES_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 99 | 111 | `NB_CHI2_RED` | measurement | float64 | `1` | `1` | `linear` |
| 100 | 112 | `O_H_JY22` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 101 | 113 | `O_H_JY22_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 102 | 114 | `LOG_Q_JY22` | measurement | float64 | `1` | `cm/s` | `log10` |
| 103 | 115 | `LOG_Q_JY22_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 104 | 116 | `LOG_U_JY22` | measurement | float64 | `1` | `U` | `log10` |
| 105 | 117 | `LOG_U_JY22_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 106 | 118 | `JY22_CHI2_MIN` | measurement | float64 | `1` | `1` | `linear` |
| 107 | 119 | `NE_SII` | measurement | float64 | `cm-3` | `cm-3` | `linear` |
| 108 | 120 | `NE_SII_ERR` | measurement | float64 | `cm-3` | `cm-3` | `linear` |
| 109 | 121 | `TE_NII` | measurement | float64 | `K` | `K` | `linear` |
| 110 | 122 | `TE_NII_ERR` | measurement | float64 | `K` | `K` | `linear` |
| 111 | 123 | `O_H_NII_K25` | measurement | float64 | `1` | `O/H` | `12+log10` |
| 112 | 124 | `O_H_NII_K25_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |
| 113 | 125 | `TE_OIII_FROM_NII_BR24` | measurement | float64 | `K` | `K` | `linear` |
| 114 | 126 | `TE_OIII_FROM_NII_BR24_ERR` | measurement | float64 | `K` | `K` | `linear` |
| — | 127 | `O_PLUS_NII_OII7325_BR24` | measurement | float64 | `1` | `ion/H+` | `linear` |
| — | 128 | `O_PLUS_NII_OII7325_BR24_ERR` | measurement | float64 | `1` | `ion/H+` | `linear` |
| 115 | 129 | `O_DPLUS_FROM_NII_BR24` | measurement | float64 | `1` | `ion/H+` | `linear` |
| 116 | 130 | `O_DPLUS_FROM_NII_BR24_ERR` | measurement | float64 | `1` | `ion/H+` | `linear` |
| — | 131 | `O_H_NII_OII7325_BR24` | measurement | float64 | `1` | `O/H` | `12+log10` |
| — | 132 | `O_H_NII_OII7325_BR24_ERR` | measurement | float64 | `dex` | `dex` | `log10 error` |

## Companions and earlier files

A FITS viewer can read every physical image above, its WCS and header
without nGIST. Keep the original filename and manifest.json together
for read_fresh, validation, integrated summaries and recovered fields.
A single module can be read without its siblings. New manifests also
retain the input grid and dimensions. Earlier manifests rely on the
product hash and mutual alignment of the image extensions.

Recover the original observed Hα map with the matched nGIST gas-bin
and spatial-binning files. A fresh calculation also requires CONFIG
and the resources described in the installation guide. Reconstructing
measurements requires the original inputs whenever the native files
omit them.

Read older FRESH-1 builds with their own manifests and check the module
schema before comparing results. The reader resolves historical names
where supported. An alias does not recalculate a quantity or supply
an absent error. ARCHIVE-1 products use Galaxy and a separate dictionary.

Generated in the development checkout with
`PYTHONPATH=src:. python -B -m scripts.native_dictionary`.
