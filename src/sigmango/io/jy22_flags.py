"""Report JY22 parameters independently and retain the original fit status."""

import numpy as np

from ..models import jy22
from ..models.inputs import NOT_EVALUATED


RUNS = "jy22_quality_runs"
QUALITY = tuple(jy22.INTEGERS.values())
RAW_FIELDS = tuple(name for name in jy22.IMAGES.values() if name not in QUALITY)
LOG_Q, LOG_U = "LOG_Q_JY22", "LOG_U_JY22"
RAW_PARAMS = ("O_H_JY22", "O_H_JY22_PREDEP", LOG_U)
PERCENTILES = tuple(k + s for k in RAW_PARAMS for s in ("_16", "_84"))
SUFFIXES = ("", "_ERR")
FIELDS_035 = (*(k + s for k in RAW_PARAMS for s in SUFFIXES), *(k for k in RAW_FIELDS if k.startswith("JY22_")))
INPUTS = (*FIELDS_035, *PERCENTILES)
PARAMS = ("O_H_JY22", LOG_Q, LOG_U)
FIELDS = (*(k + s for k in PARAMS for s in SUFFIXES), "JY22_CHI2_MIN")
INTERNAL = frozenset(INPUTS).difference(FIELDS)
ALL_FIELDS = frozenset(INPUTS).union(FIELDS)
SPECS = {k + "_ERR": dict(unit="dex", physical_unit="dex", scale="log10 error", dtype="float64")
         for k in PARAMS}
SPECS[LOG_Q] = dict(unit="1", physical_unit="cm/s", scale="log10", dtype="float64")
EDGES = {k: jy22.OH_EDGE if k.startswith("O_H_") else jy22.U_EDGE
         for k in ALL_FIELDS if k.startswith(("O_H_", "LOG_U_", "LOG_Q_"))}
FAILURES = (jy22.BAD_POSTERIOR, jy22.BAD_COVARIANCE, jy22.EXCEPTION)
CHI2_MAX = jy22.CHI2_MAX
LOG_C = jy22.LOG_C
DEPLETION = jy22.DEPLETION
SUMMARY_CARDS = {
    "JY22EST": ("MEAN", "Resolved marginal posterior mean"),
    "JY22ERR": ("POST_SD", "Resolved posterior standard deviation in dex"),
    "JY22NZ": (jy22.SHAPE[0], "Resolved abundance grid points"),
    "JY22NU": (jy22.SHAPE[1], "Resolved log U grid points"),
}


def _fields(version):
    return {"0.34": RAW_FIELDS, "0.35": FIELDS_035}.get(version, FIELDS)


def check_inventory(info):
    """Allow a single-model comparison to omit the entire JY22 block."""
    order = info["order"]
    fields = _fields(info["schema"])
    present = ALL_FIELDS.intersection(order)
    if not present and RUNS not in info["metadata"]:
        return
    start = order.index(fields[0]) if fields[0] in order else len(order)
    if (present != set(fields) or RUNS not in info["metadata"] or tuple(order[start:start + len(fields)]) != fields
            or present.intersection(info["quality"])):
        raise ValueError(f"Expected {len(fields)} adjacent JY22 measurements and internal quality information")


def _statuses(flag, chi2):
    """The failure codes are exclusive. Either edge can coexist with a poor fit."""
    skipped = flag == NOT_EVALUATED
    valid = ~skipped & ~np.isin(flag, FAILURES)
    poor = valid & (chi2 > CHI2_MAX)
    allowed = jy22.OH_EDGE | jy22.U_EDGE | jy22.POOR_FIT
    if (np.any(valid & ((flag & ~allowed) != 0)) or np.any(chi2 < 0)
            or not np.array_equal(valid, np.isfinite(chi2))
            or not np.array_equal(poor, valid & ((flag & jy22.POOR_FIT) != 0))):
        raise ValueError("Inconsistent JY22 flag or minimum chi-square")
    return {"JY22_FLAG": flag,
            "JY22_VALID": np.where(skipped, NOT_EVALUATED, valid).astype(np.int16),
            "JY22_FIT_OK": np.where(skipped, NOT_EVALUATED, valid & ~poor).astype(np.int16)}


def _support(images, statuses, fields, *, raw):
    flag = statuses["JY22_FLAG"]
    valid = statuses["JY22_VALID"] == 1
    oxygen = valid & ((flag & jy22.OH_EDGE) == 0)
    ionisation = valid & ((flag & jy22.U_EDGE) == 0)
    keep = {jy22.OH_EDGE: oxygen, jy22.U_EDGE: ionisation, None: valid}
    for key in fields:
        values = images[key]
        mask = keep[EDGES.get(key)]
        if (values.shape != flag.shape or values.dtype.name != "float64"
                or (key.endswith("_ERR") and np.any(values < 0.)) or np.isinf(values).any()
                or not np.array_equal(np.isfinite(values), valid if raw else mask)):
            raise ValueError(f"Invalid JY22 measurement or support for {key}")
    if "O_H_JY22_PREDEP_ERR" in fields and not np.array_equal(
            images["O_H_JY22_ERR"], images["O_H_JY22_PREDEP_ERR"], equal_nan=True):
        raise ValueError("Inconsistent JY22 abundance errors")
    if LOG_Q in fields and (
        not np.array_equal(images[LOG_Q], images[LOG_U] + LOG_C, equal_nan=True)
        or not np.array_equal(images[LOG_Q + "_ERR"], images[LOG_U + "_ERR"], equal_nan=True)
    ):
        raise ValueError("Inconsistent JY22 log q and log U")
    return keep


def report(images):
    """Leave the raw solver arrays and the diagnostic images unchanged."""
    if not {*QUALITY, *INPUTS} <= images.keys():
        raise ValueError("Incomplete JY22 inputs")
    flag = images["JY22_FLAG"]
    if (flag.ndim != 2 or not flag.size or images["JY22_CHI2_MIN"].shape != flag.shape
            or any(images[k].dtype.name != "int16" for k in QUALITY)):
        raise ValueError("Invalid JY22 input shapes or status types")
    statuses = _statuses(flag, images["JY22_CHI2_MIN"])
    for key in QUALITY:
        if not np.array_equal(images[key], statuses[key]):
            raise ValueError(f"Inconsistent {key} before reporting")
    masks = _support(images, statuses, INPUTS, raw=True)
    fields = {}
    for key in ("O_H_JY22", LOG_U):
        for suffix in SUFFIXES:
            fields[key + suffix] = np.where(masks[EDGES[key]], images[key + suffix], np.nan)
    fields[LOG_Q] = fields[LOG_U] + LOG_C
    fields[LOG_Q + "_ERR"] = fields[LOG_U + "_ERR"]
    # A signed flag and the exclusive row-major stop suffice for all three codes.
    flat = flag.ravel()
    stops = np.append(np.flatnonzero(flat[1:] != flat[:-1]) + 1, flat.size)
    runs = np.column_stack((stops, flat[stops - 1])).tolist()
    return fields, runs


def restore(images, metadata, *, version=None):
    """Reconstruct pre-screening status even when both parameters were rejected."""
    chi2 = images["JY22_CHI2_MIN"]
    runs = np.asarray(metadata.get(RUNS))
    if (chi2.ndim != 2 or runs.ndim != 2 or runs.shape[1] != 2
            or runs.dtype.kind != "i" or not len(runs)):
        raise ValueError("Invalid JY22 quality runs")
    stops, codes = runs.T
    if (stops[0] <= 0 or stops[-1] != chi2.size or np.any(stops[1:] <= stops[:-1])
            or np.any((codes < NOT_EVALUATED) | (codes > np.iinfo(np.int16).max))):
        raise ValueError("Invalid JY22 quality runs")
    flag = np.repeat(codes.astype(np.int16), np.diff(stops, prepend=0)).reshape(chi2.shape)
    result = _statuses(flag, chi2)
    _support(images, result, _fields(version), raw=False)
    for values in result.values():
        values.flags.writeable = False
    return result
