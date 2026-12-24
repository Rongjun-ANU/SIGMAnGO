"""Independent reporting of resolved NebulaBayes parameters in native gas files."""

import numpy as np

from ..models.inputs import NOT_EVALUATED
from ..models.nebulabayes import CREDIBLE_MASS, EXCEPTION, OPEN_INTERVAL, PARAMETERS
from ..models.pyqz import LOG_C


PARAMS = {k.upper() + "_NEBULABAYES": ("NB_" + k.upper().replace("_", "") + "_RELIABLE", bit)
          for k, (_, bit) in PARAMETERS.items()}
BOUNDS = ("", "_CI68_LOW", "_CI68_HIGH")
RAW_SUFFIXES = (*BOUNDS, "_MODE")
SUFFIXES = ("", "_ERR")
LOG_Q, LOG_U = "LOG_Q_NEBULABAYES", "LOG_U_NEBULABAYES"
REPORTED = ("O_H_NEBULABAYES", LOG_Q, LOG_U, "LOG_PK_NEBULABAYES")
DIAGNOSTICS = ("NB_CHI2_RED", "NB_NLOCALMAX")
RAW_FIELDS = (*(k + s for k in PARAMS for s in RAW_SUFFIXES), *DIAGNOSTICS)
FIELDS_032 = (*(k + s for k in REPORTED for s in BOUNDS), *DIAGNOSTICS)
FIELDS = (*(k + s for k in REPORTED for s in SUFFIXES), "NB_CHI2_RED")
ALL_FIELDS = frozenset((*RAW_FIELDS, *FIELDS_032, *FIELDS))
ERRORS = tuple(k + "_ERR" for k in PARAMS)
SPECS = {k + "_ERR": dict(unit="dex", physical_unit="dex", scale="log10 error", dtype="float64")
         for k in REPORTED}
SPECS[LOG_Q] = dict(unit="1", physical_unit="cm/s", scale="log10", dtype="float64")
STATUS = ("NB_FLAG", "NB_VALID", *(status for status, _ in PARAMS.values()))
QUALITY = (*STATUS, "NB_NLOCALMAX")
RUNS = "nebulabayes_quality_runs"
SUGGESTED_LIMIT = 10.0  # Optional inclusive upper bound on the reported reduced chi-square.


def check_inventory(info):
    """Comparison builds may omit this model entirely."""
    order = info["order"]
    fields = {"0.31": RAW_FIELDS, "0.32": FIELDS_032}.get(info["schema"], FIELDS)
    present = ALL_FIELDS.intersection(order)
    if not present and RUNS not in info["metadata"]:
        return
    start = order.index(fields[0]) if fields[0] in order else len(order)
    if (present != set(fields) or tuple(order[start:start + len(fields)]) != fields or RUNS not in info["metadata"]
            or present.intersection(info["quality"])):
        raise ValueError(f"Expected {len(fields)} NebulaBayes measurements and internal quality information")


def report(images):
    """Screen each parameter on its own bounds and edge. Keep the solver results intact."""
    required = (*STATUS, *RAW_FIELDS, *ERRORS)
    if not set(required) <= images.keys():
        raise ValueError("Incomplete NebulaBayes inputs")
    flag = images["NB_FLAG"]
    if (flag.ndim != 2 or not flag.size or any(images[k].shape != flag.shape for k in required)
            or any(images[k].dtype.name != "int16" for k in QUALITY)):
        raise ValueError("Invalid NebulaBayes input shapes or status types")
    attempted = (flag >= 0) & (flag != EXCEPTION)
    complete = attempted.copy()
    has_open = np.zeros_like(complete)
    fields = {}
    for key, (status, bit) in PARAMS.items():
        mean, low, high, mode = (images[key + s] for s in RAW_SUFFIXES)
        closed = np.isfinite(low) & np.isfinite(high)
        complete &= np.isfinite(mean) & np.isfinite(mode)
        has_open |= ~closed
        reliable = attempted & np.isfinite(mean) & closed & ((flag & bit) == 0)
        if not np.array_equal(images[status] == 1, reliable):
            raise ValueError(f"Inconsistent {status} before reporting")
        # The original solver retains the means and the unfiltered marginal modes.
        keep = reliable & np.isfinite(mode)
        error = images[key + "_ERR"]
        if np.any(keep & (~np.isfinite(error) | (error <= 0.))):
            raise ValueError(f"Invalid symmetric NebulaBayes error for {key}")
        fields[key] = np.where(keep, mode, np.nan)
        fields[key + "_ERR"] = np.where(keep, error, np.nan)
    fields[LOG_Q] = fields[LOG_U] + LOG_C
    fields[LOG_Q + "_ERR"] = fields[LOG_U + "_ERR"]
    if (not np.array_equal(complete, images["NB_VALID"] == 1)
            or np.any(attempted & (has_open != ((flag & OPEN_INTERVAL) != 0)))):
        raise ValueError("Inconsistent NebulaBayes completion or interval status")

    # Row-major runs preserve the original checks even when a value is censored.
    # Store the exclusive stop followed by five statuses and the peak count.
    columns = [images[k].ravel() for k in QUALITY]
    changed = np.logical_or.reduce([v[1:] != v[:-1] for v in columns])
    stops = np.append(np.flatnonzero(changed) + 1, flag.size)
    runs = np.column_stack([stops, *(v[stops - 1] for v in columns)]).tolist()
    return fields, runs


def restore(images, metadata, *, version="0.33"):
    """Recover signed solver statuses, including skipped inputs and failed attempts."""
    shape = images["NB_CHI2_RED"].shape
    paired = version not in ("0.31", "0.32")
    keys = QUALITY if paired else STATUS
    runs = np.asarray(metadata.get(RUNS))
    if (len(shape) != 2 or runs.ndim != 2 or runs.shape[1] != 1 + len(keys)
            or runs.dtype.kind != "i" or not len(runs)):
        raise ValueError("Invalid NebulaBayes quality runs")
    stops, flag, valid, *checks = runs.T
    skipped = flag == NOT_EVALUATED
    failed = flag == EXCEPTION
    if paired:
        peaks = checks.pop()
        if np.any(np.where(skipped | failed, peaks != NOT_EVALUATED,
                           (peaks < 0) | (peaks > np.iinfo(np.int16).max))):
            raise ValueError("Invalid NebulaBayes peak count")
    if (stops[0] <= 0 or stops[-1] != np.prod(shape) or np.any(stops[1:] <= stops[:-1])
            or np.any(~skipped & ((flag < 0) | (flag > EXCEPTION)))
            or any(np.any(np.where(skipped, v != NOT_EVALUATED, (v != 0) & (v != 1)))
                   or np.any(failed & (v != 0)) for v in (valid, *checks))):
        raise ValueError("Invalid NebulaBayes quality runs")
    lengths = np.diff(stops, prepend=0)
    result = {k: np.repeat(v.astype(np.int16), lengths).reshape(shape)
              for k, v in zip(keys, runs.T[1:], strict=True)}
    suffixes = {"0.31": RAW_SUFFIXES, "0.32": BOUNDS}.get(version, SUFFIXES)
    for key, (status, bit) in PARAMS.items():
        reliable = result[status] == 1
        reported = np.isfinite(images[key])
        if (np.any(reliable & ((result["NB_FLAG"] & bit) != 0))
                or np.any(reported & ~reliable) or np.any((result["NB_VALID"] == 1) & reliable & ~reported)):
            raise ValueError(f"Inconsistent NebulaBayes reporting for {key}")
        for suffix in suffixes:
            values = images[key + suffix]
            if (values.shape != shape or values.dtype.name != "float64" or np.isinf(values).any()
                    or not np.array_equal(np.isfinite(values), reported)
                    or (suffix == "_ERR" and np.any(values[reported] <= 0.))):
                raise ValueError(f"Invalid NebulaBayes measurement {key + suffix}")
    if version != "0.31":
        for suffix in suffixes:
            q = images[LOG_Q + suffix]
            u = images[LOG_U + suffix]
            expected = u if suffix == "_ERR" else u + LOG_C
            if q.dtype.name != "float64" or not np.array_equal(q, expected, equal_nan=True):
                raise ValueError(f"Inconsistent NebulaBayes log q and log U for {LOG_Q + suffix}")
    for array in result.values():
        array.flags.writeable = False
    return result
