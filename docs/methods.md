# Scientific methods and references

Use this guide with the [FITS dictionary](native-dictionary.md) and the
manifest saved with each build. The dictionary gives image names, units
and quality codes. The manifest identifies the inputs and settings for
that run. The choices below describe the MAUVE defaults for SIGMAnGO v0.1.

## Start with the fitted data

SIGMAnGO uses [nGIST](https://arxiv.org/abs/2411.03430) outputs derived
from VLT/MUSE observations. Cite the original observations, nGIST,
[GIST](https://arxiv.org/abs/1906.04746) and the fitting software used
in your run, including [pPXF](https://arxiv.org/abs/2208.14974) where
applicable. Record the spectral range and stellar fit. The 7000 Å
SFH16 refit supplies stellar quantities. Nebular and equivalent-width
measurements use the regular fit.

Keep the nGIST spatial `BINID` grid with the maps. A fitted value may
repeat across several spaxels. For a distribution of independent fits,
select each unique fitted bin once. For the aperture calculation,
each selected spaxel contributes once. SIGMAnGO sums the observed
line fluxes, adds their errors in quadrature and applies the attenuation
correction to the summed spectrum. The formal aperture errors assume
independent spaxels, including those in the same bin. Shared fits can
therefore introduce covariance that the errors omit.

## Stellar mass

For the fitted LIGHT weights, SIGMAnGO matches each population to its
[E-MILES](https://arxiv.org/abs/1609.05478) template and BaSTI photometry.
For population *j*, the R-band contribution is proportional to
`w_j × 10^(-0.4 R_j) / n_j`, where `w_j` is its fitted weight,
`R_j` its tabulated magnitude and `n_j` its template normalisation.
The normalised contributions weight the R-band mass-to-light ratios
for a [Chabrier IMF](https://arxiv.org/abs/astro-ph/0304382).

The observed cube supplies Bessell R photometry. The stellar attenuation
correction uses the fitted stellar colour excess at an effective wavelength
of 0.64 µm. The solar absolute R magnitude is 4.61 AB. The stellar and
nebular defaults use a distance of 16.5 Mpc and an intrinsic disc thickness
of 0.2. Check the inclination record. A missing inclination gives a
projected surface density.

Check `EBVERR` and `MLERR` before interpreting mass uncertainties.
The formal error uses the available photometric, reddening and Monte Carlo
mass-to-light terms. Distance, geometry and model systematics remain fixed.

## Hα equivalent width

The `ew` module measures Hα only. It divides the observed line flux
by the fitted continuum density with the rest-frame correction included.
The vacuum continuum window is 6557.6–6571.6 Å. Emission has positive
equivalent width. `EW_HA_ERR` propagates the line-flux uncertainty with
the continuum held fixed. A finite width can have a missing error.

## Attenuation, classification and star formation

The default [Calzetti attenuation curve](https://arxiv.org/abs/astro-ph/9911459)
uses Rᵥ = 4.05. For resolved gas, the intrinsic Hα/Hβ is 2.86. Both
Balmer lines must pass the signal-to-noise and flux cuts, by default
S/N ≥ 3 and flux ≥ 20 in units of 10⁻²⁰ erg s⁻¹ cm⁻². A detected
decrement below 2.86 gives zero colour excess. When the Balmer selection
fails, the calculation assumes zero colour excess and retains the observed
fluxes. Use `BALMER` to distinguish the two cases.

The [N II] and [S II] BPT diagrams use corrected ratios and the boundaries
of [Kauffmann et al.](https://arxiv.org/abs/astro-ph/0304239),
[Kewley et al. (2001)](https://arxiv.org/abs/astro-ph/0106324) and
[Kewley et al. (2006)](https://arxiv.org/abs/astro-ph/0605681).
Each diagram checks the central class and four uncertainty offsets.
A code of −1 means unknown or undetected. Zero means unclassified.
Use the supplied `HII` or `HII+COMP` masks for the joint selection.
Combining the two final classification images loses information about
the offsets.

SIGMAnGO adopts `SFR = 5.3 × 10⁻⁴² × (0.63 / 0.67) × L(Hα)` for the
Chabrier IMF, with luminosity in erg s⁻¹ and SFR in solar masses per
year. See [Kennicutt & Evans](https://arxiv.org/abs/1204.3552) for
the calibration context. For failed Balmer selections the Hα input
uses the larger of the observed flux and the adopted noise floor where
defined. For ordinary H II measurements require a finite `SFR_HA`
and `HII = 1`. The `SFR_UPPER` mask marks finite values outside this
selection, including composites. It carries no statistical confidence
level. SFR errors require a measured decrement.

## Oxygen abundance and plasma diagnostics

Choose a calibration appropriate to the region and apply its validity
cuts. Report oxygen abundance as 12 + log₁₀(O/H). Keep the calibration
consistent across a comparison.

| Measurement | Reference and interpretation |
| --- | --- |
| D16 and PG16 | [Dopita et al.](https://arxiv.org/abs/1601.01337) and the S calibration of [Pilyugin & Grebel](https://arxiv.org/abs/1601.08217) |
| N2S2, O3N2 and N2 | [Nagao et al.](https://arxiv.org/abs/astro-ph/0603580), [Marino et al.](https://arxiv.org/abs/1307.5316) and [Pettini & Pagel](https://arxiv.org/abs/astro-ph/0401128). The PP04 N2 fit is cubic. |
| C20 | [Curti et al.](https://arxiv.org/abs/1910.00597). O3S2 uses [O III]/Hβ and [S II]/Hα. The joint fit and the weighted combination have separate contributor counts and errors. |
| Density and temperature | [PyNeb](https://arxiv.org/abs/1410.6662). The [S II] density inversion assumes 10,000 K and is bounded at 20 and 100,000 cm⁻³. Inspect boundary values before interpreting the inferred temperatures or abundances. |
| Temperature-based abundances | [Brazzini et al.](https://arxiv.org/abs/2410.00106) and [Kreckel et al.](https://arxiv.org/abs/2507.20744). The O⁺ calculation requires all four red [O II] transitions. Total direct O/H requires O⁺ and O²⁺. The 7000 Å run lacks the red quartet. |

For the seven D16 through PP04 outputs, the quoted errors describe
measurement uncertainty. Consider calibration scatter separately.
Check line coverage before using an optional image. An absent image
and an image containing only NaNs have different meanings in the
[FITS dictionary](native-dictionary.md#nebular-058).

## Photoionisation models

| Method | Reported estimate | Sources |
| --- | --- | --- |
| [pyqz](https://github.com/fpavogt/pyqz) | Kernel density estimate | [Dopita et al. (2013)](https://arxiv.org/abs/1307.5950) and the [pyqz documentation](https://fpavogt.github.io/pyqz/understanding.html) |
| [NebulaBayes](https://github.com/ADThomas-astro/NebulaBayes) | Marginal mode | [Thomas et al. (2018)](https://arxiv.org/abs/1803.00740) |
| JY22 | Posterior mean | [Ji & Yan](https://arxiv.org/abs/2110.00612) and the interpolation grid described by [Peng et al.](https://arxiv.org/abs/2608.20239) |

SIGMAnGO prepares the spectra and uncertainties, adapts the installed
pyqz and NebulaBayes packages for the current Python environment and
collects their results. Cite the original code and paper for each
model you use. Record the model version, grid and adopted selection.

Inspect each model's validity flags and the manifest status before
using a finite value. Check grid boundaries, open intervals and fit
quality separately for each method. The three uncertainty estimates
describe different distributions.
