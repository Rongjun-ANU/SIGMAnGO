"""Spatial pyqz reporting and recovery of the original solver diagnostics."""

import numpy as np

from ..models.inputs import NOT_EVALUATED

# Leave the package's own -1 (no KDE) and decimal warning codes intact.
EXCEPTION = -98
NO_CODE = -97
INTERNAL = frozenset({"PYQZ_VALID", "PYQZ_EXCEPTION"})
KDE = ("O_H_PYQZ", "O_H_PYQZ_ERR", "LOG_Q_PYQZ", "LOG_Q_PYQZ_ERR")
OLD_OFFGRID = "PYQZ_RS_OFFGRID"
OFFGRID = "PYQZ_OFFGRID"
MEASUREMENTS = (*KDE, "LOG_U_PYQZ", "LOG_U_PYQZ_ERR", OLD_OFFGRID)
REPORTED = (*MEASUREMENTS[:-1], OFFGRID)
QUALITY = INTERNAL | {"PYQZ_FLAG"}
RUNS = "pyqz_quality_runs"
SUGGESTED_LIMIT = 32.0  # Percent. Never used to mask the measurements.


def check_inventory(info, *, manifest=False):
    """A partial comparison can omit pyqz altogether."""
    order = info["order"]
    has_runs = RUNS in info["metadata"]
    if not has_runs and not set((*MEASUREMENTS, OFFGRID, "PYQZ_FLAG")).intersection(order):
        return
    fields = REPORTED if manifest else MEASUREMENTS
    start = order.index(fields[0]) if fields[0] in order else len(order)
    if (has_runs != manifest or (OLD_OFFGRID if manifest else OFFGRID) in order
            or any(("PYQZ_FLAG" in info[k]) == manifest for k in ("order", "quality"))
            or "PYQZ_FLAG" in info["masks"] or set(fields).intersection(info["quality"])
            or tuple(order[start:start + len(fields)]) != fields):
        raise ValueError("Expected seven adjacent pyqz measurements and matching quality information")


def encode(images):
    """Disambiguate the adapter's -99 using input support and recorded exceptions."""
    if not {*INTERNAL, "PYQZ_FLAG", *MEASUREMENTS} <= images.keys():
        raise ValueError("Incomplete pyqz inputs")
    flag = images["PYQZ_FLAG"].copy()
    valid, failed = images["PYQZ_VALID"], images["PYQZ_EXCEPTION"]
    if (flag.dtype.name != "int32" or flag.ndim != 2 or failed.dtype != bool
            or valid.shape != flag.shape or failed.shape != flag.shape
            or np.any((flag < -1) & (flag != NOT_EVALUATED))):
        raise ValueError("Invalid native pyqz status or flag")
    skipped = valid == NOT_EVALUATED
    if np.any((failed & skipped) | ((failed | skipped) & (flag != NOT_EVALUATED))):
        raise ValueError("Inconsistent pyqz exception or skipped fit")
    flag[(flag == NOT_EVALUATED) & ~skipped] = NO_CODE
    flag[failed] = EXCEPTION
    return flag


def decode(images):
    """Recover the pre-selection status from the original values or a 0.29 file."""
    flag = images["PYQZ_FLAG"]
    if (flag.dtype.name != "int32" or flag.ndim != 2
            or np.any((flag < -1) & ~np.isin(flag, (NOT_EVALUATED, EXCEPTION, NO_CODE)))):
        raise ValueError("Invalid stored PYQZ_FLAG")
    skipped = flag == NOT_EVALUATED
    failed = flag == EXCEPTION
    empty = skipped | failed
    complete = np.ones(flag.shape, bool)
    for key in MEASUREMENTS:
        data = images[key]
        if data.shape != flag.shape or data.dtype.kind != "f" or not np.isnan(data[empty]).all():
            raise ValueError(f"Invalid pyqz measurement or support for {key}")
        if key in KDE:
            complete &= np.isfinite(data)
    status = complete.astype(np.int16)
    status[skipped] = NOT_EVALUATED
    status.flags.writeable = failed.flags.writeable = False
    return {"PYQZ_VALID": status, "PYQZ_EXCEPTION": failed}


def _support(flag, valid):
    """The package concatenates decimal digits. Tests 1 and 3 need multiple grids."""
    codes = np.unique(flag)

    def warned(digits):
        return np.isin(flag, [c for c in codes if any(d in str(c) for d in digits)])

    # An absent code cannot establish which parameter passed the checks.
    joint = (valid == 1) & (flag >= 0) & ~warned("89")
    oxygen, ionisation = joint & ~warned("4"), joint & ~warned("2")
    return {key: oxygen if key in KDE[:2] else ionisation for key in REPORTED[:-1]}


def report(images):
    """Mask only resolved FITS pairs. Preserve the adapter arrays and integrated fits."""
    flag = encode(images)
    status = decode(dict(images, PYQZ_FLAG=flag))["PYQZ_VALID"]
    if not np.array_equal(status, images["PYQZ_VALID"]):
        raise ValueError("PYQZ_VALID disagrees with the original estimates and errors")
    fields = {key: np.where(keep, images[key], np.nan) for key, keep in _support(flag, status).items()}
    fields[OFFGRID] = images[OLD_OFFGRID]

    # Consecutive pixels often share a bin. Store an exclusive stop, the 0.29
    # code and the original completeness status per run in row-major order.
    codes, states = flag.ravel(), status.ravel()
    changed = (codes[1:] != codes[:-1]) | (states[1:] != states[:-1])
    stops = np.append(np.flatnonzero(changed) + 1, codes.size)
    runs = np.column_stack((stops, codes[stops-1], states[stops-1])).tolist()
    return fields, runs


def restore(images, metadata):
    """Recover original flags and input support even where reported pairs are NaN."""
    off = images[OFFGRID]
    if (off.ndim != 2 or off.dtype.name != "float64"
            or not (np.isnan(off) | ((off >= 0.) & (off <= 100.))).all()):
        raise ValueError("Invalid PYQZ_OFFGRID percentage")
    runs = np.asarray(metadata.get(RUNS))
    if (runs.ndim != 2 or runs.shape[1] != 3 or runs.dtype.kind != "i" or not len(runs)):
        raise ValueError("Invalid pyqz quality runs")
    stops, codes, states = runs.T
    if (stops[0] <= 0 or stops[-1] != off.size or np.any(stops[1:] <= stops[:-1])
            or np.any(codes > np.iinfo(np.int32).max)
            or np.any((codes < -1) & ~np.isin(codes, (NOT_EVALUATED, EXCEPTION, NO_CODE)))
            or not np.isin(states, (NOT_EVALUATED, 0, 1)).all()
            or np.any((codes == NOT_EVALUATED) != (states == NOT_EVALUATED))
            or np.any((codes == EXCEPTION) & (states != 0))):
        raise ValueError("Invalid pyqz quality runs")
    lengths = np.diff(stops, prepend=0)
    flag = np.repeat(codes.astype(np.int32), lengths).reshape(off.shape)
    valid = np.repeat(states.astype(np.int16), lengths).reshape(off.shape)
    failed = flag == EXCEPTION
    if not np.isnan(off[failed | (valid == NOT_EVALUATED)]).all():
        raise ValueError("Unexpected PYQZ_OFFGRID outside a returned fit")
    for key, keep in _support(flag, valid).items():
        values = images[key]
        if (values.shape != off.shape or values.dtype.name != "float64"
                or not np.array_equal(np.isfinite(values), keep) or np.isinf(values).any()):
            raise ValueError(f"Invalid pyqz reporting support for {key}")
    flag[failed | (flag == NO_CODE)] = NOT_EVALUATED
    flag.flags.writeable = valid.flags.writeable = failed.flags.writeable = False
    return {"PYQZ_FLAG": flag, "PYQZ_VALID": valid, "PYQZ_EXCEPTION": failed}
