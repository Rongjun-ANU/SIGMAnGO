"""Density, temperature and oxygen branches evaluated before region cuts.

Keep numerical history separate from reported values. In resolved gas maps
each oxygen ion requires its own detection and accepted temperature.
"""

from functools import cache
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np

from ..config import GasSettings
from ..coverage import (BR24_FROM_NII, NII_LINES, OII_RED, OIII_PAIR, O_PLUS, O_DPLUS, O_TOTAL,
                        OXYGEN_LINES, REQUIRED, oxygen_fields)
from ..io.inputs import CHECKOUT, SII_LOOKUP, require_file
from ..io.provenance import digest
from ..nebular.extinction import FLOOR_DRAWS, FLOOR_SEED, _balmer_good, sii_ratio_error
from ..regions import line_quality
from . import nitrogen_errors, oxygen_errors


LOOKUP_SHA = "fff0c3c4a3c6fb1ad6683f5d985b914625ab6812124260674229c07204433ef8"
OII_WAVES = (7318.92, 7319.99, 7329.67, 7330.73)
OII_EXPRESSION = "I(5,2)+I(4,2)+I(5,3)+I(4,3)"
OIII_EXPRESSION = "L(4959)+L(5007)"
LEGACY_OII = "L(7318)+L(7319)+L(7329)+L(7330)"
SOLVER_FLAGS = ("NE_SII_FLAG",) + tuple(name + "_SOLVER_FLAG" for name in
                                       ("TE_NII", "TE_SIII_BR24", "O_PLUS", "O_DPLUS_NII_OII7325", "O_DPLUS_BR24"))
NO_INPUT = -99
SII_TEMPERATURE = 10000.
SII_REFINE_FROM = 1.e4
K25_LIMITS = (8000., 13000.)
K25_SLOPE = -1.19
K25_INTERCEPT = 9.68
BR24_SIII_SLOPE = 1.22
BR24_SIII_INTERCEPT = -2000.
BR24_OIII_SLOPE = 0.80
BR24_OIII_INTERCEPT = 2000.
# SIGMAnGO uses the segment of the fitted line inside Brazzini Fig. 3.
# Both intersections lie inside its horizontal [6000, 13000] K limits.
BR24_NII_LIMITS = tuple((s - BR24_SIII_INTERCEPT) / BR24_SIII_SLOPE for s in (6000., 13000.))


def k25_in_range(t):
    return (t >= K25_LIMITS[0]) & (t <= K25_LIMITS[1])


def k25_measurements(t, dt):
    """Kreckel et al. (2025), Eq. 1, with measurement error alone in dex."""
    return K25_INTERCEPT + K25_SLOPE * (t / 1.e4), abs(K25_SLOPE) * dt / 1.e4


def _quadrature(*terms):
    # As in the archive, omit nonfinite error terms, with NaN for no terms.
    valid = np.zeros_like(terms[0], dtype=bool)
    total = np.zeros_like(terms[0], dtype=float)
    for term in terms:
        finite = np.isfinite(term)
        total += np.where(finite, term**2, 0.)
        valid |= finite
    return np.where(valid, np.sqrt(total), np.nan)


def _sum(pairs, lines):
    if len(lines) == 1:
        return pairs[lines[0]]
    flux, errors = zip(*(pairs[k] for k in lines), strict=True)
    return sum(flux), _quadrature(*errors)


def _ratio(numerator, denominator, scale=1.):
    a, da = numerator
    b, db = denominator
    with np.errstate(divide="ignore", invalid="ignore"):
        r = a / b
        error = np.abs(r) * np.sqrt((da / a)**2 + (db / b)**2)
    valid = (a > 0) & (b > 0) & np.isfinite(r)
    return np.where(valid, scale * r, np.nan), np.where(valid, scale * error, np.nan)


def _grid(path):
    """Use the pinned 10,000 K row, without a cache writer or interpolating in T."""
    data = require_file(path).read_bytes()
    if sha256(data).hexdigest() != LOOKUP_SHA:
        raise ValueError("Unexpected [S II] emissivity lookup")
    with np.load(BytesIO(data), allow_pickle=False) as table:
        row, = np.flatnonzero(table["temperature_grid"] == SII_TEMPERATURE)
        return table["density_grid"], table["ratio_grid_2d"][row]


def _sii_root(atom, value, x, y):
    """Refine on the single lookup interval containing this ratio at 10,000 K."""
    from scipy.optimize import brentq

    i = np.searchsorted(x, value)
    if i == len(x) or value < x[0]:
        raise ValueError("[S II] ratio outside the density grid")
    if value == x[i]:
        return y[i]

    def residual(density):
        a = atom.getEmissivity(SII_TEMPERATURE, density, wave=6716)
        b = atom.getEmissivity(SII_TEMPERATURE, density, wave=6731)
        return float(a / b) - value

    # Sorting by increasing ratio puts the higher density at the lower index.
    return brentq(residual, y[i], y[i - 1])


def derive_density(corrected, detected, velocity, atom, grid, *, legacy=False, raw=None, settings=GasSettings()):
    """Invert the corrected doublet. Raw fits give the resolved ratio error.

    Standalone inversion tests may supply an independent doublet directly.
    The integrated catalogue retains the P5 recipe.
    """
    numerator, denominator = corrected["SII6716"], corrected["SII6730"]
    shape = np.shape(velocity)
    if (len(shape) != 2 or detected.dtype != bool or detected.shape != shape
            or any(np.shape(x) != shape for x in (*numerator, *denominator))):
        raise ValueError("Expected aligned [S II] pairs, detections and V_STARS2")
    if raw is not None and not legacy:
        a, b = numerator[0], denominator[0]
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            ratio = a / b
        ratio = np.where((a > 0.) & (b > 0.) & np.isfinite(ratio) & (ratio > 0.), ratio, np.nan)
        error = sii_ratio_error(raw, ratio, settings)
    else:
        ratio, error = _ratio(numerator, denominator)
    if not legacy and raw is None:
        # Apply the caps only to physical central pairs. A perturbed ratio
        # can cross zero even when both measured fluxes are positive.
        ratio = np.where(ratio > 0., ratio, np.nan)
        usable = (numerator[1] >= 0.) & (denominator[1] >= 0.) & np.isfinite(error)
        error = np.where(usable, error, np.nan)
    densities, ratios = grid
    if (densities.ndim != 1 or densities.size < 2 or ratios.shape != densities.shape
            or densities[0] != 20. or not np.all(np.isfinite(densities))
            or not np.all(np.isfinite(ratios)) or ratios[-1] <= 0.
            or not np.all(np.diff(densities) > 0.) or not np.all(np.diff(ratios) < 0.)):
        raise ValueError("Expected a strictly decreasing [S II] ratio on an increasing density grid")
    x, y = ratios[::-1], densities[::-1]

    @cache
    def exact(value):
        try:
            if legacy:
                return float(atom.getTemDen(value, tem=SII_TEMPERATURE, wave1=6716, wave2=6731)), False
            return _sii_root(atom, value, x, y), False
        except Exception:
            # The original method keeps a finite interpolant on scalar failure.
            return np.nan, True

    def invert(values):
        if legacy:
            valid = np.isfinite(values) & (values > 0)
            result = np.interp(np.where(valid, values, np.nan), x, y, left=np.nan, right=20.)
            attempt = valid & (~np.isfinite(result) | (result >= SII_REFINE_FROM))
        else:
            # np.interp returns the end densities on either plateau.
            # Only in-grid ratios can be refined against the emissivities.
            result = np.interp(values, x, y)
            attempt = (values >= x[0]) & (values <= x[-1]) & (result >= SII_REFINE_FROM)
        failed = np.zeros_like(attempt)
        raised = np.zeros_like(attempt)
        if attempt.any():
            distinct, back = np.unique(values[attempt], return_inverse=True)
            solutions, exceptions = zip(*(exact(v) for v in distinct), strict=True)
            solved = np.asarray(solutions)[back.ravel()]
            raised[attempt] = np.asarray(exceptions)[back.ravel()]
            ok = np.isfinite(solved) & (solved > 0)
            if not legacy:
                ok &= (solved >= densities[0]) & (solved <= densities[-1])
            failed[attempt] = ~ok
            result[attempt] = np.where(ok, solved, result[attempt])
        return result, attempt, failed, raised

    ne, attempt, failed, raised = invert(ratio)
    fixed = (ratio >= atom.getLowDensRatio(wave1=6716, wave2=6731)) | (ne < 20.)
    ne[fixed] = 20.
    floor = (ratio >= x[-1]) & ~fixed
    # Low/high describe the ratio. The density runs in the opposite direction.
    with np.errstate(over="ignore"):
        r_low, r_high = ratio - error, ratio + error
    low, _, low_failed, low_raised = invert(np.maximum(r_low, 1.e-30) if legacy else r_low)
    high, _, high_failed, high_raised = invert(r_high)
    available = np.isfinite(ratio)
    if legacy:
        replace_low = ~np.isfinite(low) | (low < 20.)
        replace_high = ~np.isfinite(high) | (high < 20.)
        low[replace_low], high[replace_high] = 20., 20.
        uncertainty = np.where(available, 0.5 * np.abs(high - low), np.nan)
        uncertainty[fixed] = 0.
    else:
        replace_low = (r_low < x[0]) | (r_low > x[-1])
        replace_high = (r_high < x[0]) | (r_high > x[-1])
        uncertainty = np.maximum(np.abs(low - ne), np.abs(high - ne))
    flag = np.zeros(shape, np.int16)
    for bit, condition in ((1, raised), (2, low_raised), (4, high_raised),
                           (8, low_failed), (16, high_failed), (32, replace_low), (64, replace_high)):
        flag[condition] |= bit
    flag[~available | (ratio <= 0)] = NO_INPUT
    footprint = np.isfinite(velocity)
    filled = footprint & ~(detected & np.isfinite(ne))
    images = dict(NE_SII=ne, NE_SII_ERR=uncertainty, SII_DENSITY_VALID=detected,
                  NE_SII_ALL=np.where(footprint, np.where(filled, 20., ne), np.nan),
                  NE_SII_FILLED=filled, NE_SII_FLOOR=floor, NE_SII_FIXED20=fixed,
                  NE_SII_EXACT_HIDEN=attempt, NE_SII_EXACT_FAILED=failed,
                  NE_SII_ERR_FALLBACK=available & (replace_low | replace_high),
                  NE_SII_ERR_MISSING=available & ~np.isfinite(error))
    if legacy:
        images["NE_SII_SOLVER_FLAG"] = flag
    else:
        images["NE_SII_FLAG"] = flag
        images["NE_SII_CEILING"] = ratio <= x[0]
    return images


def _solve(fn, *values, flag, endpoint=False):
    """Submit each distinct positive input tuple once, retaining per-pixel support."""
    valid = np.logical_and.reduce([np.isfinite(x) & (x > 0) for x in values])
    if not endpoint:
        flag[~valid] = NO_INPUT
    result = np.full(valid.shape, np.nan)
    if not valid.any():
        return result
    rows, index = np.unique(np.column_stack([x[valid] for x in values]), axis=0, return_inverse=True)
    try:
        output = np.asarray(fn(*rows.T), dtype=float).reshape(len(rows))
    except Exception:
        # PyNeb's vector routines can fail on isolated points. As in the
        # original driver, retry separately. Never suppress a broken solver.
        output = np.full(len(rows), np.nan)
        flag[valid] |= 128 if endpoint else 1
        failed = np.zeros(len(rows), bool)
        for i, row in enumerate(rows):
            try:
                output[i] = fn(*row)
            except Exception:
                failed[i] = True
        if failed.all():
            raise
        flag[valid] |= failed[index.ravel()].astype(np.int16) * (256 if endpoint else 2)
    result[valid] = output[index.ravel()]
    return result


def _temperature(t):
    return np.where(np.isfinite(t) & (t >= 1000.) & (t <= 30000.), t, np.nan)


def _propagate(fn, pairs, floors, *, flag, temperature=False, density_ceiling=None):
    values = [v for v, _ in pairs]
    central = _solve(fn, *values, flag=flag)
    flag[(flag >= 0) & (~np.isfinite(central) | (central <= 0))] |= 4
    if temperature:
        flag[np.isfinite(central) & (central > 0) & ((central < 1000.) | (central > 30000.))] |= 8
        central = _temperature(central)
    valid = np.isfinite(central) & (central > 0)
    differences = []
    for i, ((x, dx), floor) in enumerate(zip(pairs, floors, strict=True)):
        args = values.copy()
        ok = valid & np.isfinite(dx)
        flag[valid & ~ok] |= 16
        args[i] = np.where(ok, np.maximum(x - dx, floor), np.nan)
        low = _solve(fn, *args, flag=flag, endpoint=True)
        upper = x + dx
        # Density is the last input of both the temperature and ionic solves.
        if density_ceiling is not None and i == len(pairs) - 1:
            upper = np.minimum(upper, density_ceiling)
        args[i] = np.where(ok, upper, np.nan)
        high = _solve(fn, *args, flag=flag, endpoint=True)
        flag[ok & ~np.isfinite(low)] |= 32
        flag[ok & ~np.isfinite(high)] |= 64
        differences.append(0.5 * np.abs(high - low))
    return central, _quadrature(*differences)


def _inferred(pair, slope, intercept, coefficient_error, scatter):
    t, dt = pair
    value = _temperature(slope * t + intercept)
    error = np.sqrt((slope * dt)**2 + (coefficient_error * t)**2
                    + (coefficient_error * 1.e4)**2 + scatter**2)
    return value, np.where(np.isfinite(value), error, np.nan)


def _br24_siii_from_nii(pair):
    return _inferred(pair, BR24_SIII_SLOPE, BR24_SIII_INTERCEPT, 0.01, 724.)


def _br24_oiii_from_siii(pair):
    return _inferred(pair, BR24_OIII_SLOPE, BR24_OIII_INTERCEPT, 0.02, 1270.)


def _predict_oiii(t):
    """Evaluate the two linear fits without a reporting cut on the draws."""
    sulphur = BR24_SIII_SLOPE * t + BR24_SIII_INTERCEPT
    return BR24_OIII_SLOPE * sulphur + BR24_OIII_INTERCEPT


def br24_from_nii(t, dt, *, legacy_error=False):
    """Infer [O III] via [S III] using Brazzini et al. (2024), Eqs. 1 and B.1.

    Select on the central nitrogen temperature and propagate its measured
    error through both slopes. Only gas 0.48 included calibration terms
    in this standalone pair.
    """
    selected = (t >= BR24_NII_LIMITS[0]) & (t <= BR24_NII_LIMITS[1])
    t, dt = np.where(selected, t, np.nan), np.where(selected, dt, np.nan)
    if legacy_error:
        return _br24_oiii_from_siii(_br24_siii_from_nii((t, dt)))
    return _predict_oiii(t), abs(BR24_OIII_SLOPE * BR24_SIII_SLOPE) * dt


def derive_temperatures(coverage, raw, corrected, density, *, cut=3., noise=20., sn_only=True, atom_factory=None,
                        legacy_oii=False, diagnostics=None, density_ceiling=None, resolved_oxygen=False):
    """Solve temperatures and ions. Archive comparisons retain the joint oxygen branch."""
    shape = np.shape(density[0])

    def pair(key, data):
        values = tuple(np.asarray(x, dtype=float) for x in data)
        if len(shape) != 2 or len(values) != 2 or any(x.shape != shape for x in values):
            raise ValueError(f"Expected aligned value and error images for {key}")
        return values

    density = pair("NE_SII", density)
    needed = {line for method, lines in REQUIRED.items() if method != "NE_SII"
              and coverage.supports(method) for line in lines}
    fields = oxygen_fields(coverage.lines) if resolved_oxygen else ()
    for key in fields[::2]:
        needed.update(OXYGEN_LINES[key])

    def inputs(data):
        if "SIII9068" in needed and "SIII9069" in data:
            if "SIII9068" in data:
                raise ValueError("Ambiguous gas line SIII9068")
            data = {**data, "SIII9068": data["SIII9069"]}
        return {k: pair(k, data[k]) for k in needed}

    raw, corrected = inputs(raw), inputs(corrected)
    result = {}

    @cache
    def atom(element, stage):
        if atom_factory is None:
            from pyneb import Atom
            return Atom(element, stage)
        return atom_factory(element, stage)

    @cache
    def detected(*lines):
        mask = line_quality(*_sum(raw, lines), cut=cut, noise=noise, sn_only=sn_only).detected
        if diagnostics is not None and len(lines) > 1:
            label = {NII_LINES[1:]: "NII6548_6583", OIII_PAIR: "OIII4959_5007", OII_RED: "OII7325"}[lines]
            diagnostics[label + "_DETECTED"] = mask
        return mask

    @cache
    def common():
        return (detected("HB4861") & detected("HA6562") & detected("SII6716")
                & detected("SII6730") & np.isfinite(density[0]))

    def save(name, values):
        result[name], result[name + "_ERR"] = values
        return values

    def solver_flag(name):
        flag = np.zeros(shape, np.int16)
        if diagnostics is not None:
            diagnostics[name + "_SOLVER_FLAG"] = flag
        return flag

    def measure(key, element, stage, ratio, expression):
        def solve(r, n):
            return atom(element, stage).getTemDen(r, den=n, to_eval=expression)
        return save(key, _propagate(solve, (ratio, density), (1.e-30, 20.),
                                    flag=solver_flag(key), temperature=True, density_ceiling=density_ceiling))

    def nitrogen():
        ratio = _ratio(corrected["NII5754"], _sum(corrected, NII_LINES[1:]))
        te = measure("TE_NII", "N", 2, ratio, nitrogen_errors.EXPRESSION)
        result["NII_TE_VALID"] = common() & detected("NII5754") & detected(*NII_LINES[1:])
        return te

    def sulphur():
        # The former 3.5 factor cancelled between the data and the model.
        # Invert the observed 6312/9069 ratio using the two distinct levels.
        ratio = _ratio(corrected["SIII6312"], corrected["SIII9068"])
        te = measure("TE_SIII_BR24", "S", 3, ratio, "I(5,4)/I(4,2)")
        result["SIII_TE_VALID"] = common() & detected("SIII6312") & detected("SIII9068")
        return te

    temperatures = coverage.evaluate({"TE_NII": nitrogen, "TE_SIII_BR24": sulphur})
    if temperatures and diagnostics is not None:
        diagnostics["COMMON_TE"] = common()

    def k25():
        t, dt = temperatures["TE_NII"]
        in_range = k25_in_range(t)
        if diagnostics is not None:
            diagnostics["NII_K25_IN_RANGE"] = in_range
        result["NII_K25_VALID"] = result["NII_TE_VALID"] & in_range
        # Preserve the original recipe for the archive comparison scripts.
        # The resolved calculation below uses the joint temperature error.
        z, measurement = k25_measurements(t, dt)
        err = np.sqrt(measurement**2 + (0.14 * (t / 1.e4))**2 + 0.15**2)
        save("O_H_NII_K25", (z, err))

    @cache
    def ionic_ratio(lines):
        return _ratio(_sum(corrected, lines), corrected["HB4861"], 100.)

    def ion(name, stage, lines, te, expression):
        def solve(r, t, n):
            return atom("O", stage).getIonAbundance(int_ratio=r, tem=t, den=n, to_eval=expression, Hbeta=100.)
        return _propagate(solve, (ionic_ratio(lines), te, density), (1.e-30, 1000., 20.),
                          flag=solver_flag(name), density_ceiling=density_ceiling)

    @cache
    def oxygen_plus():
        # Integer nGIST names alias two pairs of nearest wavelengths in PyNeb.
        return ion("O_PLUS", 2, OII_RED, temperatures["TE_NII"], LEGACY_OII if legacy_oii else OII_EXPRESSION)

    def oxygen(*, direct):
        gate = result["NII_TE_VALID"] & detected(*OII_RED) & detected(*OIII_PAIR)
        if direct:
            gate &= result["SIII_TE_VALID"]
            ts = temperatures["TE_SIII_BR24"]
            label, method, chain = "BR24", "BR24_DIRECT", "BR24"
        else:
            ts = _br24_siii_from_nii(temperatures["TE_NII"])
            label, method, chain = "NII_OII7325", "NII_OII7325", "NII_CHAIN"
        result[method + "_VALID"] = gate
        to = save("TE_OIII_" + chain, _br24_oiii_from_siii(ts))
        a, da = save("O_PLUS_" + label, oxygen_plus())
        key = "O_DPLUS_" + label
        b, db = save(key, ion(key, 3, OIII_PAIR, to, OIII_EXPRESSION))
        total = a + b
        valid = np.isfinite(total) & (total > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            z = 12. + np.log10(total)
            error = np.sqrt(da**2 + db**2) / (np.log(10.) * total)
        save("O_H_" + method, (np.where(valid, z, np.nan),
                               np.where(valid & np.isfinite(error), error, np.nan)))

    coverage.evaluate({"NII_K25": k25, "BR24_DIRECT": lambda: oxygen(direct=True)})
    if not resolved_oxygen:
        coverage.evaluate({"NII_OII7325": lambda: oxygen(direct=False)})
    elif fields:
        # Keep the per-input numerical probes as solver history. The native
        # measurement errors come from joint flux draws in calculate().
        valid = result["NII_TE_VALID"]
        if O_PLUS in fields:
            plus, _ = oxygen_plus()
            use = valid & detected(*OII_RED) & np.isfinite(plus) & (plus > 0.)
            result[O_PLUS] = np.where(use, plus, np.nan)
        if O_DPLUS in fields:
            to = br24_from_nii(*temperatures["TE_NII"])
            dplus, _ = ion("O_DPLUS_NII_OII7325", 3, OIII_PAIR, to, OIII_EXPRESSION)
            use = valid & detected(*OIII_PAIR) & np.isfinite(dplus) & (dplus > 0.)
            result[O_DPLUS] = np.where(use, dplus, np.nan)
        if O_TOTAL in fields:
            # Preserve the original input check independently of solver success.
            result["NII_OII7325_VALID"] = valid & detected(*OII_RED) & detected(*OIII_PAIR)
            result[O_TOTAL] = oxygen_errors.total(result[O_PLUS], result[O_DPLUS])
    return result


def calculate(coverage, raw, corrected, velocity, *, cut=3., noise=20., lookup=CHECKOUT / SII_LOOKUP,
              rv=4.05, intrinsic=2.86):
    """Build native plasma images and record only the atomic data actually used."""
    import pyneb as pn

    if not coverage.supports("NE_SII"):
        raise ValueError("Missing [S II] density inputs")
    recipe = dict(pyneb=pn.__version__, atoms={}, temperature_k=SII_TEMPERATURE, floor_cm3=20.,
                  exact_threshold_cm3=SII_REFINE_FROM, lookup=lookup.name, lookup_sha256=LOOKUP_SHA)

    @cache
    def create(element, stage):
        atom = pn.Atom(element, stage)
        ion = element + str(stage)
        levels = element.lower() + "_" + "i" * stage + "_levels.dat"
        files = (Path(atom.atomPath) / atom.atomFile, Path(atom.collPath) / atom.collFile,
                 Path(pn.__file__).parent / "atomic_data/levels" / levels)
        recipe["atoms"][ion] = {path.name: digest(path) for path in files}
        if ion == "O2":
            transitions = [tuple(atom.getTransition(w)) for w in OII_WAVES]
            if transitions != [(5, 2), (4, 2), (5, 3), (4, 3)]:
                raise ValueError("Unexpected [O II] red multiplet transitions")
        if element == "O" and "hbeta" not in recipe:
            name = pn.atomicData.getDataFile("H1", "rec")
            recipe["hbeta"] = {name: digest(Path(pn.atomicData.getDirForFile(name)) / name)}
        return atom

    sii = create("S", 2)
    grid = _grid(lookup)
    recipe.update(low_density_ratio=float(sii.getLowDensRatio(wave1=6716, wave2=6731)),
                  lookup_max_ratio=float(grid[1].max()), lookup_min_ratio=float(grid[1].min()),
                  lookup_max_density_cm3=float(grid[0].max()), density_solver="monotone-brentq",
                  density_bounds="clip", density_error="max-excursion",
                  density_reddening="shared-decrement", density_floor_draws=FLOOR_DRAWS,
                  density_floor_seed=FLOOR_SEED, plasma_detection="sn-only")
    detected = [line_quality(*raw[k], cut=cut, sn_only=True).detected for k in ("SII6716", "SII6730")]
    # The joint reddening decision still needs the Balmer flux threshold.
    settings = GasSettings(cut=cut, noise=noise, rv=rv, intrinsic=intrinsic)
    images = derive_density(corrected, detected[0] & detected[1], velocity, sii, grid,
                            raw=raw, settings=settings)
    density = images["NE_SII"], images["NE_SII_ERR"]
    images.update(derive_temperatures(coverage, raw, corrected, density, cut=cut, sn_only=True, resolved_oxygen=True,
                                      atom_factory=create, diagnostics=images, density_ceiling=grid[0][-1]))
    if "TE_NII" in images:
        # Keep the original perturbations for the internal solver history
        # and the separate measured-sulphur pathway at longer wavelengths.
        t = images["TE_NII"]
        accepted = images["NII_TE_VALID"] & np.isfinite(t)
        balmer = _balmer_good(raw, settings)
        err, fraction = nitrogen_errors.measurement_error(raw, balmer, t, accepted, create("N", 2), grid, settings)
        images["TE_NII_ERR"][accepted] = err[accepted]
        images["O_H_NII_K25"], images["O_H_NII_K25_ERR"] = k25_measurements(t, err)
        images.update(zip(BR24_FROM_NII, br24_from_nii(np.where(accepted, t, np.nan), err), strict=True))
        recipe.update(nitrogen_mc=nitrogen_errors.recipe(),
                      nitrogen_no_draws=int(np.count_nonzero(fraction == 0.)))
        if O_PLUS in images:
            # Coverage fixes the recipe even if no bin reaches the solver.
            # Only atoms actually opened above belong in the file inventory.
            recipe.update(oii_expression=OII_EXPRESSION, oii_wavelengths=list(OII_WAVES))
        if O_PLUS in images or O_DPLUS in images:
            errors, missing = oxygen_errors.measurement_errors(
                raw, balmer, images, create, grid, settings, _predict_oiii,
                {O_PLUS: OII_EXPRESSION, O_DPLUS: OIII_EXPRESSION})
            images.update(errors)
            recipe.update(oxygen_mc=oxygen_errors.recipe(), oxygen_no_draws=missing)
    return images, recipe
