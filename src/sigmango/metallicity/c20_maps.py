"""Resolved C20 recipe for native gas files from schema 0.28."""

import numpy as np

from . import curti20 as c20
from .strong_line_errors import draw_corrected
from ..config import GasSettings
from ..regions import BPT_LINES


DRAWS = 8192
FLUX_SEED = 4201
CALIBRATION_SEED = 4202
MIN_SECONDARY = .16
BASE = ("R3", "N2", "S2")
# Linear combinations of the three corrected log ratios. In particular,
# at the R3 plateau the two composites share the same oxygen measurement.
COEFFICIENTS = {"R3": (1, 0, 0), "N2": (0, 1, 0), "S2": (0, 0, 1),
                "O3N2": (1, -1, 0), "O3S2": (1, 0, -1)}
COUNTS = ("COMBINED_C20_NMETHOD", "COMBINED_C20_WEIGHTED_NMETHOD")
MEASUREMENTS = ("O_H_COMBINED_C20", "O_H_COMBINED_C20_ERR", "O_H_COMBINED_C20_WEIGHTED",
                "O_H_COMBINED_C20_WEIGHTED_ERR", "COMBINED_C20_WEIGHTED_SCATTER")


def recipe():
    """Keep the revised resolved estimator distinct from legacy and integrated runs."""
    return dict(id="MAUVE-C20-HA-2", reference="10.1093/mnras/stz2910",
                methods=list(c20.METHODS), o3s2_denominator=c20.O3S2_BALMER, zero=c20.ZERO,
                coefficients={k: list(c) for k, (c, _) in c20.CALIBRATIONS.items()},
                scatter_dex={k: s for k, (_, s) in c20.CALIBRATIONS.items()},
                x_range=list(c20.X_RANGE), prior=None, log_rms=c20.LOG_RATIO_RMS.copy(),
                detection="DETECTED and GOOD on each direct line",
                errors="shared raw flux covariance, individual excursions plus abundance scatter",
                combination="joint chi-square, median and larger excursion from P16 or P84",
                weighted="inverse variance, sqrt(1/sum(weights)) and weighted RMS in quadrature",
                draws=DRAWS, flux_seed=FLUX_SEED, calibration_seed=CALIBRATION_SEED,
                secondary_fraction=MIN_SECONDARY, r3_max=c20.R3_MAX_LOG_RATIO,
                s2_min_delta_chi2=c20.S2_MIN_DELTA_CHI2, s2_max_chi2=c20.S2_MAX_CHI2)


def individual_checks(corrected, masks, images, *, reports=None):
    """Recover 17 checks without raw uncertainties, a prior or a new MC run.

    The input flags precede branch, plateau and abundance cuts. Count all
    mathematical solutions, including ratios with failed line detections.
    """
    checks = {}
    for name, y, _, _, usable, _, required in c20._inputs(corrected, c20.O3S2_BALMER):
        key = "O_H_" + name + "_C20"
        value, error = images[key], images[key + "_ERR"]
        solutions = reports[name].solutions if reports is not None else c20.solve(name, y)
        checks["C20_" + name + "_NROOT"] = solutions.count
        ok = usable & np.isfinite(y)
        for line in required:
            ok &= masks[line + "_DETECTED"] & masks[line + "_GOOD"]
        label = "O3S2_RS32" if name in ("O3S2", "RS32") else name
        if name != "RS32":
            checks["C20_" + label + "_INPUT_OK"] = ok
        valid = np.isfinite(value)
        if reports is None:
            # The original S2 likelihood needs raw fit errors. For two
            # roots check membership and eligibility, not a new likelihood.
            low, high = solutions.abundances
            first = np.isclose(low, value, atol=1.e-14, rtol=0.)
            second = np.isclose(high, value, atol=1.e-14, rtol=0.)
            pair = solutions.count == 2
            allowed = first & (solutions.count == 1)
            if name == "N2":
                allowed |= pair & first
            elif name == "O3N2":
                allowed |= pair & second
            elif name == "R3":
                allowed &= y <= c20.R3_MAX_LOG_RATIO
                r3_ok = ok & (y <= c20.R3_MAX_LOG_RATIO)
            elif name == "S2":
                allowed |= pair & (first | second) & r3_ok
            if (np.any(valid & ~(ok & allowed & np.isfinite(error) & (error > 0.)))
                    or np.any(~valid & ~(np.isnan(value) & np.isnan(error)))):
                raise ValueError(f"Inconsistent individual C20 pair {key}")
        checks[key + "_VALID"] = valid
    return checks


def _unresolved(splits, draws):
    """The smaller side must include at least 16% of the finite refits."""
    if not len(splits):
        return False
    z = draws[np.isfinite(draws)]
    if not z.size:
        return False
    for split in splits:
        lower = np.count_nonzero(z < split)
        if min(lower, z.size - lower) / z.size >= MIN_SECONDARY:
            return True
    return False


def _methods(r, s, plateau):
    """Choose the Table 3 set for a measured N2 and at least one other ratio."""
    if r and plateau:
        return ("N2", "S2", "O3N2", "O3S2") if s else ("N2", "O3N2")
    if not r:
        return ("N2", "S2")
    return BASE if s else ("R3", "N2")


def _reduce(methods, doubles):
    """Remove a double-valued input only after the measured joint fit splits.

    Prefer dropping S2 when both N2 and S2 turn over. Never keep a
    composite containing the line removed from the reduced set.
    """
    if "S2" in methods and "S2" in doubles:
        return tuple(k for k in methods if k not in ("S2", "O3S2"))
    if "N2" in methods and "N2" in doubles:
        return tuple(k for k in methods if k not in ("N2", "O3N2"))
    if "O3N2" in methods and "O3N2" in doubles:
        return tuple(k for k in methods if k != "O3N2")
    return ()


def _fit(methods, observed, covariance, samples, residuals, doubles):
    """Return final contributing ratios and last summary, including rejected fits."""
    selected = methods
    summary = None
    while len(selected) >= 2:
        design = np.array([COEFFICIENTS[k] for k in selected], float)
        model = c20._joint_model(selected, design @ covariance @ design.T)
        splits = c20._branch_splits(model, design @ observed)
        shifted = np.column_stack([samples[k] - residuals[k] for k in selected])
        draws = c20._refit(model, shifted)
        summary = c20.summarize_joint(draws)
        if not _unresolved(splits, draws):
            # Boundary rejection alone never triggers a reduced fit.
            return selected, summary
        selected = _reduce(selected, doubles)
        if selected in (("R3", "S2"), ("S2", "O3S2")):
            # No listed joint pair after removing N2. A lone valid
            # individual can still be used by the caller.
            break
    return selected, summary

def _log_ratios(lines):
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        r = np.log10(lines["OIII5006"] / lines["HB4861"])
        n = np.log10(lines["NII6583"] / lines["HA6562"])
        s = np.log10((lines["SII6716"] + lines["SII6730"]) / lines["HA6562"])
        return dict(R3=r, N2=n, S2=s, O3N2=r-n, O3S2=r-s)


def _joint(raw, corrected, masks, settings, reports, checks, progress):
    """Fit each distinct measured spectrum once, then restore the spatial grid."""
    balmer = masks["BALMER"]
    r, n, s = (checks[f"C20_{name}_INPUT_OK"] for name in BASE)
    observed = _log_ratios({k: corrected[k][0] for k in BPT_LINES})
    plateau = observed["R3"] > c20.R3_MAX_LOG_RATIO
    # Only multi-ratio fits need sampling. Singletons copy the matching
    # individual pair. With no N2 there is no listed multi-ratio fit.
    multi = n & (r | s)
    used = {k: np.zeros_like(balmer) for k in c20.LOG_RATIO_RMS}
    for key, eligible in zip(BASE, (r & ~plateau, n, s), strict=True):
        used[key] = ~multi & eligible & np.isfinite(reports[key].value)
    unsupported = used["R3"] & used["S2"]
    used["R3"][unsupported] = used["S2"][unsupported] = False
    value = np.full(balmer.shape, np.nan)
    error = np.full_like(value, np.nan)
    if not multi.any():
        return value, error, used

    # Keep missing lines outside a selected combination from invalidating it.
    # Identical tuples must also have matching detection and BALMER decisions.
    rows = np.column_stack([a[multi] for k in BPT_LINES for a in raw[k]] +
                           [balmer[multi], r[multi], s[multi]])
    rows[~np.isfinite(rows)] = 0.
    unique, first, inverse = np.unique(rows, axis=0, return_index=True, return_inverse=True)
    del rows
    indices = np.flatnonzero(multi)
    pick = indices[first]
    fits = unique[:, :-2]
    raw_pairs = {k: (fits[:, 2*i], fits[:, 2*i+1]) for i, k in enumerate(BPT_LINES)}
    lines = {k: tuple(a.flat[pick] for a in corrected[k]) for k in BPT_LINES}
    errors, (rn, rs, ns) = c20._ratio_moments(raw_pairs, lines, balmer.flat[pick], settings)
    vr, vn, vs = (errors[k]**2 for k in BASE)
    covariance = np.array([[vr, rn, rs], [rn, vn, ns], [rs, ns, vs]]).transpose(2, 0, 1)
    centres = np.column_stack([observed[k].flat[pick] for k in BASE])
    # Common random numbers keep identical results under any spatial ordering.
    normals = np.random.default_rng(FLUX_SEED).standard_normal((DRAWS, len(BPT_LINES))).T
    residual_sets = {}
    fitted = np.full((len(pick), 2), np.nan)
    employed = {k: np.zeros(len(pick), bool) for k in used}
    for i, pixel in enumerate(pick):
        if progress and (i == 0 or (i+1) % 500 == 0 or i+1 == len(pick)):
            progress(i+1, len(pick), pixel)
        methods = _methods(r.flat[pixel], s.flat[pixel], plateau.flat[pixel])
        needed = np.any([COEFFICIENTS[k] for k in methods], axis=0)
        # Zero only unused rows/columns, avoiding 0 * NaN in projections.
        cov = np.where(np.outer(needed, needed), covariance[i], 0.)
        if not np.isfinite(cov).all():
            continue
        centre = np.where(needed, centres[i], 0.)
        if methods not in residual_sets:
            noise = np.random.default_rng(CALIBRATION_SEED).standard_normal((DRAWS, len(methods)))
            residual_sets[methods] = {k: noise[:, j] * c20.LOG_RATIO_RMS[k] for j, k in enumerate(methods)}
        perturbed = draw_corrected(fits[i:i+1], normals, settings)
        samples = _log_ratios({k: a[0] for k, a in perturbed.items()})
        doubles = {k for k in methods if reports[k].solutions.count.flat[pixel] == 2}
        selected, result = _fit(methods, centre, cov, samples, residual_sets[methods], doubles)
        if len(selected) >= 2 and "N2" not in selected:
            selected = tuple(k for k in selected if np.isfinite(reports[k].value.flat[pixel]))
            if len(selected) != 1:
                continue
        if len(selected) >= 2:
            fitted[i] = result.value, result.error
        for key in selected:
            employed[key][i] = True
    inverse = inverse.ravel()
    value.flat[indices], error.flat[indices] = fitted[inverse].T
    for key, selected in employed.items():
        used[key].flat[indices] = selected[inverse]
    return value, error, used


def calculate(raw, corrected, masks, settings=GasSettings(), *, progress=None):
    """Calculate the six pairs and seven combined images before any BPT selection."""
    reports = c20.report_individual(corrected, masks, raw=raw, settings=settings)
    images = {}
    for name, result in reports.items():
        key = "O_H_" + name + "_C20"
        images[key], images[key + "_ERR"] = result.value, result.error
    checks = individual_checks(corrected, masks, images, reports=reports)
    images.update(checks)
    value, error, used = _joint(raw, corrected, masks, settings, reports, checks, progress)
    images.update(c20.joint_and_weighted_images(value, error, used=used, individual=reports))
    return images
