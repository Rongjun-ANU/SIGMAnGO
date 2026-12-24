"""Native per-line detection images and the original raw comparisons."""

import numpy as np

from ..coverage import WAVELENGTHS
from ..nebular.extinction import calzetti
from .development import LINE_STATES


FLAGS = frozenset(f"{line}_FLAG" for line in WAVELENGTHS)
MASKS = frozenset(f"{line}_{state.upper()}" for line in WAVELENGTHS for state in LINE_STATES)
EXCEPTIONS = "line_comparison_exceptions"


def detection_flag(detected, unusable):
    """One pre-correction detection image, also for views of earlier files."""
    flag = detected.astype(np.float32)
    flag[unusable] = np.nan
    return flag


def _comparisons(images, line, detected, failed, gas):
    """Recover legacy raw comparisons, leaving ambiguous positions for the manifest.

    Through 0.25 the flags already include the flux cut. From 0.26, compare
    corrected flux with the *equally scaled* raw floor. Never use corrected
    errors to infer S/N. Preserve original decisions near roundoff at the
    scaled boundary, or when the correction is unavailable.
    """
    if gas is None:
        return detected, failed
    flux = images[line + "_FLUX_CORR"]
    ebv = images["GAS_E_BV"]
    if flux.shape != detected.shape or ebv.shape != detected.shape:
        raise ValueError(f"Misaligned line flag inputs for {line}")
    with np.errstate(over="ignore", invalid="ignore"):
        floor = gas["noise"] * 10**(.4 * calzetti(WAVELENGTHS[line], gas["rv"]) * ebv)
        close = (ebv != 0.) & np.isclose(flux, floor, rtol=64*np.finfo(float).eps, atol=0.)
        known = detected & np.isfinite(flux) & np.isfinite(floor) & ~close
        return known & (flux >= floor), failed | (known & (flux < floor))


def encode(images, lines, *, gas=None):
    """Write 0, 1 and NaN. Keep only otherwise unrecoverable raw comparisons."""
    flags, exceptions = {}, {}
    for line in lines:
        names = [f"{line}_{state.upper()}" for state in LINE_STATES]
        if any(k not in images or images[k].dtype != bool for k in names):
            raise ValueError(f"Missing or non-Boolean line masks for {line}")
        good, bad = images[line + "_GOOD"], images[line + "_BAD"]
        detected, failed = images[line + "_DETECTED"], images[line + "_FAILED"]
        unusable = images[line + "_UNUSABLE"]
        if (unusable.ndim != 2 or any(images[k].shape != unusable.shape for k in names)
                or np.any(good & bad) or np.any(detected & failed)
                or np.any(~unusable & ~(good | bad))
                or not np.array_equal(detected | failed, ~unusable)):
            raise ValueError(f"Inconsistent line masks for {line}")
        passed, rejected = _comparisons(images, line, detected, failed, gas)
        if np.any((passed & ~good) | (rejected & ~bad)):
            raise ValueError(f"Inconsistent line masks for {line}")
        flags[line + "_FLAG"] = detection_flag(detected, unusable)
        for suffix, state in (("_GOOD", good & ~passed), ("_BAD", bad & ~rejected)):
            positions = np.flatnonzero(state)
            if positions.size:
                exceptions[line + suffix] = positions.tolist()
    return flags, exceptions


def decode(images, lines, exceptions, *, gas=None):
    """Restore all five selections using the flag convention of the input schema."""
    masks = {}
    if not isinstance(exceptions, dict) or set(exceptions) - {
            line + suffix for line in lines for suffix in ("_GOOD", "_BAD")}:
        raise ValueError("Unexpected raw line comparison exceptions")
    for line in lines:
        flag = images[line + "_FLAG"]
        if flag.ndim != 2 or flag.dtype.name != "float32":
            raise ValueError(f"Invalid line flag type for {line}")
        detected, failed, unusable = flag == 1, flag == 0, np.isnan(flag)
        if not (detected | failed | unusable).all():
            raise ValueError(f"Invalid line flag value for {line}")
        masks[line + "_DETECTED"] = detected
        masks[line + "_FAILED"] = failed
        masks[line + "_UNUSABLE"] = unusable
        passed, rejected = _comparisons(images, line, detected, failed, gas)
        missing = ~(passed | rejected)
        for suffix, state in (("_GOOD", passed), ("_BAD", rejected)):
            name = line + suffix
            if name in exceptions:
                indices = np.asarray(exceptions[name])
                if (indices.ndim != 1 or indices.dtype.kind != "i" or np.any(indices < 0)
                        or np.any(indices >= flag.size) or np.any(np.diff(indices) <= 0)
                        or not missing.flat[indices].all()):
                    raise ValueError(f"Invalid raw line comparison positions for {name}")
                state = state.copy()
                state.flat[indices] = True
            masks[name] = state
        if np.any(masks[line + "_GOOD"] & masks[line + "_BAD"]):
            raise ValueError(f"Conflicting raw line comparisons for {line}")
        if np.any(~unusable & ~(masks[line + "_GOOD"] | masks[line + "_BAD"])):
            raise ValueError(f"Missing raw line comparison for {line}")
    for values in masks.values():
        values.flags.writeable = False
    return masks
