"""Calzetti attenuation and uncertainty propagation from independent raw fits."""

import numpy as np

from ..config import GasSettings
from ..coverage import WAVELENGTHS
from ..regions import BPT_LINES, line_quality


FLOOR_DRAWS = 32768
FLOOR_SEED = 741


def calzetti(wavelength_a, rv=4.05):
    w = np.asarray(wavelength_a, dtype=float) / 10000.
    if not np.all((w >= .12) & (w <= 2.2)):
        raise ValueError("Wavelength outside the Calzetti domain")
    k = np.empty_like(w)
    blue = w < .63
    k[blue] = 2.659 * (-2.156 + 1.509/w[blue] - .198/w[blue]**2 + .011/w[blue]**3) + rv
    k[~blue] = 2.659 * (-1.857 + 1.040/w[~blue]) + rv
    return k


def _floor_errors(ha, ea, hb, eb, floor, ka, kb, *, log_ha=False):
    """Propagate a measured zero through the clipped decrement in small batches."""
    # Repeated spaxels in the same fit must get the same result. Reuse the
    # standard normal pairs so the errors do not depend on order or batching.
    fits, index = np.unique(np.column_stack((ha, ea, hb, eb)), axis=0, return_inverse=True)
    za, zb = np.random.default_rng(FLOOR_SEED).standard_normal((2, FLOOR_DRAWS))
    errors = np.empty((3 if log_ha else 2, len(fits)))
    dk = kb - ka
    for start in range(0, len(fits), 32):
        block = slice(start, start + 32)
        a, sa, b, sb = fits[block].T[:, :, None]
        aa, bb = a + sa*za, b + sb*zb
        # Hold the measured detection decision fixed. Reject a nonpositive
        # pair from both lines because it has no physical log decrement.
        ratio = np.where((aa > 0.) & (bb > 0.), np.maximum(aa / bb / floor, 1.), np.nan)
        for i, (sample, centre, k) in enumerate(((aa, a, ka), (bb, b, kb))):
            corrected = sample * ratio**(k / dk)
            if log_ha and i == 0:
                # Fixed distance, SFR conversion and geometry cancel in
                # log10(Sigma_draw) - log10(Sigma_measured).
                offsets = np.log10(corrected / centre)
                lo, hi = np.nanpercentile(offsets, (16, 84), axis=1, overwrite_input=True)
                errors[2, block] = np.maximum(-lo, hi)
            low, high = np.nanpercentile(corrected, (16, 84), axis=1, overwrite_input=True)
            errors[i, block] = np.maximum(centre[:, 0] - low, high - centre[:, 0])
    return errors[:, index.ravel()]


def _balmer_good(raw, settings):
    def good(key):
        return line_quality(*raw[key], cut=settings.cut, noise=settings.noise).good

    return good("HA6562") & good("HB4861")


def sii_ratio_error(raw, ratio, settings=GasSettings()):
    """Uncertainty of the linear, corrected [S II] ratio from the observed fits."""
    keys = ("HA6562", "HB4861", "SII6716", "SII6730")
    if ratio.ndim != 2 or any(np.shape(v) != ratio.shape for key in keys for v in raw[key]):
        raise ValueError("Expected the sulphur ratio and four raw line pairs on one grid")
    (ha, ea), (hb, eb), (a, da), (b, db) = (raw[key] for key in keys)
    ka, kb, k1, k2 = (calzetti(WAVELENGTHS[j], settings.rv) for j in keys)
    power = (k1 - k2) / (kb - ka)
    balmer = _balmer_good(raw, settings)
    valid = (np.isfinite(ratio) & (ratio > 0.)
             & np.logical_and.reduce([np.isfinite(v) & (v > 0.) for v in (a, da, b, db)]))
    measured = valid & balmer & np.logical_and.reduce(
        [np.isfinite(v) & (v > 0.) for v in (ha, ea, hb, eb)])
    result = np.full(ratio.shape, np.nan)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        positive = measured & (ha / hb > settings.intrinsic)
        # Balmer non-detections use the raw doublet with E(B-V) fixed at zero.
        analytic = (valid & ~balmer) | positive
        variance = (da / a)**2 + (db / b)**2
        # Above the floor, R is proportional to (Ha/Hb)**power. The same
        # decrement acts on both sulphur lines and enters only via k1 - k2.
        variance[positive] += power**2 * ((ea[positive] / ha[positive])**2
                                          + (eb[positive] / hb[positive])**2)
        result[analytic] = ratio[analytic] * np.sqrt(variance[analytic])

    zero = measured & ~positive
    if zero.any():
        # Reuse the BPT streams for each named line, including the sulphur
        # pair. Identical fits on a spatial bin need only one set of draws.
        normals = np.random.default_rng(FLOOR_SEED).standard_normal((len(BPT_LINES), FLOOR_DRAWS))
        z = dict(zip(BPT_LINES, normals, strict=True))
        data = np.column_stack([v[zero] for j in keys for v in raw[j]])
        fits, inverse = np.unique(data, axis=0, return_inverse=True)
        errors = np.empty(len(fits))
        for start in range(0, len(fits), 24):
            part = slice(start, start + 24)
            x, sx, y, sy, u, su, v, sv = fits[part].T[:, :, None]
            aa, bb, first, second = (value + sigma*z[key] for key, value, sigma in
                                     zip(keys, (x, y, u, v), (sx, sy, su, sv), strict=True))
            keep = (aa > 0.) & (bb > 0.) & (first > 0.) & (second > 0.)
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                decrement = np.maximum(aa / bb / settings.intrinsic, 1.)
                draws = first / second * decrement**power
            draws[~keep | ~np.isfinite(draws)] = np.nan
            lo, hi = np.nanpercentile(draws, (16, 84), axis=1, overwrite_input=True)
            centre = (u / v)[:, 0]
            errors[part] = np.maximum(centre - lo, hi - centre)
        result[zero] = errors[inverse.ravel()]
    return result


def correct_resolved_lines(raw, velocity, settings=GasSettings(), *, balmer_covariance=True, floor_mc=True,
                           floor_log_ha_out=None):
    """Use zero attenuation on failed detections. For catalogue reconstruction,
    floor_mc=False restores 0.20 and balmer_covariance=False restores both
    original Balmer errors from earlier files. Optional floor_log_ha_out
    receives log Hα excursions in dex from these same draws, NaN elsewhere.
    """
    balmer = _balmer_good(raw, settings)
    if floor_log_ha_out is not None:
        if (not (balmer_covariance and floor_mc) or floor_log_ha_out.shape != balmer.shape
                or floor_log_ha_out.dtype != np.float64):
            raise ValueError("Expected a matching float64 log Hα output with Balmer sampling enabled")
        floor_log_ha_out.fill(np.nan)
    return _correct_lines(raw, velocity, settings, balmer, balmer_covariance=balmer_covariance,
                          floor_mc=balmer_covariance and floor_mc, floor_log_ha_out=floor_log_ha_out)


def correct_lines(raw, velocity, settings=GasSettings()):
    """Correct an ungated decrement, including spectra summed over an aperture."""
    return _correct_lines(raw, velocity, settings, None, balmer_covariance=False, floor_mc=False)


def _correct_lines(raw, velocity, settings, balmer, *, balmer_covariance, floor_mc, floor_log_ha_out=None):
    ha, ea = raw["HA6562"]
    hb, eb = raw["HB4861"]
    k = {key: calzetti(WAVELENGTHS[key], settings.rv) for key in raw}
    dk = k["HB4861"] - k["HA6562"]
    floor = settings.intrinsic
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        if balmer is None:
            ratio = ha / hb
            ratio = np.where(~np.isfinite(ratio) & np.isfinite(velocity), floor, ratio)
        else:
            footprint = np.isfinite(velocity) | np.isfinite(ha) | np.isfinite(hb)
            fallback = footprint & ~balmer
            ratio = np.where(fallback, floor, np.nan)
            np.divide(ha, hb, out=ratio, where=balmer)
        ebv = 2.5 / dk * np.log10(np.maximum(ratio, floor) / floor)
        valid = (np.isfinite(ha) & np.isfinite(hb) & np.isfinite(ea) & np.isfinite(eb)
                 & (ha > 0) & (hb > 0) & (ea >= 0) & (eb >= 0))
        err = abs(2.5 / (dk * np.log(10.))) * np.sqrt((ea / ha)**2 + (eb / hb)**2)
        err = np.where(valid, err, np.nan)
        if balmer is not None:
            err = np.where(balmer, err, np.nan)
        if balmer_covariance:
            # Above the floor F_alpha / F_beta is fixed. Both log fluxes
            # respond to the raw log fluxes with coefficients k_beta/dk
            # and -k_alpha/dk. Include each measured error only once.
            active = balmer & valid & (ebv > 0.)
            fractional = np.hypot((k["HB4861"] / dk) * (ea[active] / ha[active]),
                                  (k["HA6562"] / dk) * (eb[active] / hb[active]))
        corrected = {}
        for key, (flux, error) in raw.items():
            scale = 10**(.4 * k[key] * ebv)
            value = flux * scale
            dust = np.abs(value) * np.log(10.) * .4 * np.abs(k[key]) * err
            propagated = np.sqrt((error * scale)**2 + dust**2)
            if balmer is not None:
                propagated = np.where(fallback, error, propagated)
            if balmer_covariance and key in ("HA6562", "HB4861"):
                propagated[active] = value[active] * fractional
            corrected[key] = value, propagated
        if floor_mc:
            zero = balmer & valid & (ebv == 0.)
            if zero.any():
                errors = _floor_errors(ha[zero], ea[zero], hb[zero], eb[zero], floor,
                                       k["HA6562"], k["HB4861"], log_ha=floor_log_ha_out is not None)
                corrected["HA6562"][1][zero], corrected["HB4861"][1][zero] = errors[:2]
                if floor_log_ha_out is not None:
                    floor_log_ha_out[zero] = errors[2]
    return ebv, err, corrected
