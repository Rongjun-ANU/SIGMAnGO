"""Measurement errors for the seven resolved strong-line calibrations outside C20."""

import numpy as np

from ..config import GasSettings
from ..coverage import WAVELENGTHS
from ..nebular.extinction import FLOOR_DRAWS, FLOOR_SEED, calzetti
from ..regions import BPT_LINES
from . import strong_lines


# Match the existing paired Balmer and BPT samples, including line order.
DRAWS = FLOOR_DRAWS
SEED = FLOOR_SEED
_BATCH = 16


def _invert_n06(level):
    """Vectorised inverse of the monotone N06 cubic for the Monte Carlo draws.

    Translating x = Z - 8.69 by c2/(3*c3) gives y^3 + p*y = t with
    p > 0. The hyperbolic form gives its unique real root without a
    polynomial eigensolve per draw. Keep the original measured inversion.
    """
    c0, c1, c2, c3 = strong_lines.N06_COEFFICIENTS
    shift = c2 / (3. * c3)
    a = np.sqrt(c1 / (3. * c3) - shift**2)
    t = (level - c0) / c3 + shift * (c1 / c3 - 2. * shift**2)
    return 8.69 - shift + 2. * a * np.sinh(np.arcsinh(t / (2. * a**3)) / 3.)


def draw_corrected(fits, normals, settings):
    """Draw lines in BPT_LINES order from rows of raw pairs ending in BALMER."""
    lines = {}
    for i, line in enumerate(BPT_LINES):
        flux, err = fits[:, 2*i:2*i+2].T[:, :, None]
        draw = flux + err * normals[i]
        # A nonpositive line invalidates only the diagnostics using it.
        lines[line] = np.where((err > 0.) & (draw > 0.) & np.isfinite(draw), draw, np.nan)
    measured = fits[:, -1, None].astype(bool)
    if measured.any():
        k = calzetti([WAVELENGTHS[line] for line in BPT_LINES], settings.rv)
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            ratio = lines["HA6562"] / lines["HB4861"] / settings.intrinsic
            # A bad measured pair invalidates the shared correction. At
            # assumed zero even a missing Balmer line leaves other ratios intact.
            decrement = np.where(measured, np.maximum(ratio, 1.), 1.)
            for line, exponent in zip(BPT_LINES, k / (k[1] - k[0]), strict=True):
                lines[line] *= decrement**exponent
    return lines


def _sample(fits, normals, settings):
    lines = draw_corrected(fits, normals, settings)
    return strong_lines._evaluate(lines, *strong_lines._indices(lines), invert_n06=_invert_n06)


def _percentiles(draws):
    """Summarise each spectrum independently without imposing calibration cuts."""
    count = np.isfinite(draws).sum(axis=1)
    usable = count > 0
    bounds = np.full((2, len(draws)), np.nan)
    if usable.any():
        bounds[:, usable] = np.nanpercentile(draws[usable], (16, 84), axis=1, overwrite_input=True)
    return bounds, count / draws.shape[1]


def measurement_errors(raw, balmer, maps, checks, settings=GasSettings()):
    """Return symmetric dex errors and internal finite-draw fractions per method.

    The caller supplies full central maps and final validity masks, including
    measured line detections. Repeated fitted spectra reuse the same samples.
    No cut on a draw depends on its S/N, calibration interval or branch.
    """
    if balmer.ndim != 2 or balmer.dtype != bool:
        raise ValueError("Expected a two-dimensional Boolean BALMER mask")
    keys = strong_lines.ABUNDANCE_KEYS
    use = np.zeros_like(balmer)
    for key in keys:
        valid = checks[key + "_VALID"]
        if valid.dtype != bool or valid.shape != use.shape or maps[key].shape != use.shape:
            raise ValueError(f"Expected aligned abundance and validity maps for {key}")
        use |= valid
    errors = {key + "_ERR": np.full(use.shape, np.nan) for key in keys}
    fractions = {key: np.full(use.shape, np.nan) for key in keys}
    if not use.any():
        return errors, fractions

    # A bin can have missing inputs at some spaxels. Group by the actual
    # fitted pairs and BALMER, using zero error to mark unavailable fits.
    data = np.empty((np.count_nonzero(use), 2*len(BPT_LINES) + 1))
    for i, line in enumerate(BPT_LINES):
        flux, err = raw[line]
        if flux.shape != use.shape or err.shape != use.shape:
            raise ValueError(f"Expected aligned raw fits for {line}")
        f, e = flux[use], err[use]
        ok = np.isfinite(f) & np.isfinite(e) & (e > 0.)
        data[:, 2*i] = np.where(ok, f, 0.)
        data[:, 2*i+1] = np.where(ok, e, 0.)
    data[:, -1] = balmer[use]
    fits, index = np.unique(data, axis=0, return_inverse=True)
    del data
    index = index.ravel()
    normals = np.random.default_rng(SEED).standard_normal((len(BPT_LINES), DRAWS))
    summaries = {key: np.empty((3, len(fits))) for key in keys}
    for start in range(0, len(fits), _BATCH):
        part = slice(start, start + _BATCH)
        samples = _sample(fits[part], normals, settings)
        for key in keys:
            bounds, fraction = _percentiles(samples.pop(key))
            summaries[key][:2, part] = bounds
            summaries[key][2, part] = fraction

    for key in keys:
        valid = checks[key + "_VALID"]
        centre = maps[key][valid]
        low, high, fraction = summaries[key][:, index[valid[use]]]
        errors[key + "_ERR"][valid] = np.maximum(centre - low, high - centre)
        fractions[key][valid] = fraction
    return errors, fractions
