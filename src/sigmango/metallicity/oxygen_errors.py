"""Joint raw-flux propagation for the resolved BR24 oxygen measurements."""

import numpy as np

from ..coverage import O_PLUS, O_DPLUS, O_TOTAL, OXYGEN_LINES, WAVELENGTHS
from ..nebular.extinction import calzetti
from . import nitrogen_errors as nitrogen


# The nGIST amplitudes are tied. Use each component's own measured
# flux and error, with the same standard normal for members of a pair.
TIES = {"OIII4958": "OIII5006", "OII7318": "OII7329", "OII7319": "OII7330"}


def recipe():
    return dict(draws=nitrogen.DRAWS, seed=nitrogen.SEED, ties=dict(TIES),
                statistic="max-excursion-p16-p84", temperature="central-limits-only",
                inputs="joint-raw-flux", calibration="excluded", failures="omit-undefined")


def total(plus, dplus):
    """Sum the linear ions before taking the logarithm, including on each draw."""
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        z = 12. + np.log10(plus + dplus)
    return np.where((plus > 0.) & (dplus > 0.) & np.isfinite(z), z, np.nan)


def _ratios(fit, measured, ions, z, settings):
    """Return corrected line sums relative to the same realised Hβ."""
    def draw(k):
        f, e = fit[k]
        return f + e*z[TIES.get(k, k)]

    hb = draw("HB4861")
    hb = np.where(hb > 0., hb, np.nan)
    kb = calzetti(WAVELENGTHS["HB4861"], settings.rv)
    dk = kb - calzetti(WAVELENGTHS["HA6562"], settings.rv)
    result = {}
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        if measured:
            ha = draw("HA6562")
            bd = np.where(ha > 0., np.maximum(ha / hb / settings.intrinsic, 1.), np.nan)
        else:
            # Even at assumed zero attenuation Hβ is a measured denominator.
            bd = 1.
        for ion in ions:
            # The detection is on the sum. Requiring every faint red line
            # to be positive on every draw would bias the sum upwards.
            terms = (draw(k) * bd**((calzetti(WAVELENGTHS[k], settings.rv)-kb)/dk)
                     for k in OXYGEN_LINES[ion])
            result[ion] = 100. * sum(terms) / hb
    return result


def _ion(atom, expression, r, t, n):
    """Use the central PyNeb transitions and default Hβ emissivity domain."""
    ok = np.isfinite(r) & (r > 0.) & np.isfinite(t) & (t > 0.) & np.isfinite(n) & (n > 0.)
    out = np.full_like(t, np.nan)

    def evaluate(indices):
        try:
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                out[indices] = atom.getIonAbundance(int_ratio=r[indices], tem=t[indices],
                                                   den=n[indices], to_eval=expression, Hbeta=100.)
        except (ArithmeticError, ValueError, np.linalg.LinAlgError):
            # Isolate a bad draw without losing valid neighbours.
            if len(indices) > 1:
                mid = len(indices) // 2
                evaluate(indices[:mid])
                evaluate(indices[mid:])

    if ok.any():
        evaluate(np.flatnonzero(ok))
    return np.where(np.isfinite(out) & (out > 0.), out, np.nan)


def measurement_errors(raw, balmer, images, create, grid, settings, predict, expressions):
    """Return one symmetric error per available quantity and failed counts.

    No detection, BPT or reporting cut is repeated on a draw. Each accepted
    ion can survive a missing input or a failed solution for the other ion.
    """
    ions = [key for key in (O_PLUS, O_DPLUS) if key in images]
    keys = [key for key in OXYGEN_LINES if key in images]
    errors = {k + "_ERR": np.full(balmer.shape, np.nan) for k in keys}
    use = np.isfinite(images["TE_NII_ERR"]) & np.logical_or.reduce([np.isfinite(images[k]) for k in ions])
    if use.any():
        lines = (*nitrogen.LINES, *(k for ion in ions for k in OXYGEN_LINES[ion]))
        # Include the central support in the unique row. Spectra with a
        # missing uncertainty for one ion still contribute to the other.
        rows = np.column_stack([x[use] for k in lines for x in raw[k]] + [balmer[use]])
        central = np.column_stack([images[k][use] for k in ions])
        # Group missing components together without passing the sorting
        # sentinel to any physical calculation.
        labels = np.column_stack((rows, central))
        labels[~np.isfinite(labels)] = np.inf
        _, first, inverse = np.unique(labels, axis=0, return_index=True, return_inverse=True)
        data = rows[first]
        tn_inputs = np.column_stack((data[:, :2*len(nitrogen.LINES)], data[:, -1]))
        z = nitrogen.normal_draws(("OII7329", "OII7330"))
        centres = {k: images[k][use][first] for k in keys}
        result = {k: np.full(len(first), np.nan) for k in keys}
        for part, densities, temps in nitrogen.plasma_draws(tn_inputs, z, create("N", 2), grid, settings):
            for i, (n, t) in enumerate(zip(densities, temps, strict=True), start=part.start):
                fit = dict(zip(lines, data[i, :-1].reshape(-1, 2), strict=True))
                available = [k for k in ions if np.isfinite(centres[k][i])
                             and all(np.isfinite(fit[line][1]) and fit[line][1] > 0.
                                     for line in (*OXYGEN_LINES[k], "HB4861"))]
                ratios = _ratios(fit, data[i, -1], available, z, settings)
                draws = {}
                for k in available:
                    stage = 2 if k == O_PLUS else 3
                    temp = t if k == O_PLUS else predict(t)
                    draws[k] = _ion(create("O", stage), expressions[k], ratios[k], temp, n)
                if O_PLUS in draws and O_DPLUS in draws:
                    draws[O_TOTAL] = total(draws[O_PLUS], draws[O_DPLUS])
                for k, samples in draws.items():
                    valid = samples[np.isfinite(samples)]
                    if valid.size:
                        lo, hi = np.percentile(valid, (16, 84))
                        centre = centres[k][i]
                        result[k][i] = max(centre - lo, hi - centre)
        for k in keys:
            errors[k + "_ERR"][use] = result[k][inverse.ravel()]
    empty = {k: int(np.count_nonzero(np.isfinite(images[k]) & np.isnan(errors[k + "_ERR"]))) for k in keys}
    return errors, empty
