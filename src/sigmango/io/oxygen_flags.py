"""Native oxygen pairs and exact recovery of their five internal checks."""

import numpy as np

from ..coverage import BR24_FROM_NII, O_PLUS, O_DPLUS, O_TOTAL, OXYGEN_NAMES, oxygen_fields
from ..metallicity import oxygen_errors
from ..models.inputs import NOT_EVALUATED
from . import quality_bytes


KEY = "oxygen_checks"
DETECTED = {O_PLUS: "OII7325_DETECTED", O_DPLUS: "OIII4959_5007_DETECTED"}
SOLVER = {O_PLUS: "O_PLUS_SOLVER_FLAG", O_DPLUS: "O_DPLUS_NII_OII7325_SOLVER_FLAG"}
VALID = "NII_OII7325_VALID"
CHECKS = frozenset((*DETECTED.values(), *SOLVER.values(), VALID))
SPECS = {
    k: dict(unit="1", physical_unit="ion/H+", scale="linear", dtype="float64")
    for ion in DETECTED for k in (ion, ion + "_ERR")
}
SPECS[O_TOTAL] = dict(unit="1", physical_unit="O/H", scale="12+log10", dtype="float64")
SPECS[O_TOTAL + "_ERR"] = dict(unit="dex", physical_unit="dex", scale="log10 error", dtype="float64")


def encode(images):
    """Preserve measured sum detections and signed solver events, including weak fits."""
    history = {}
    for ion, key in DETECTED.items():
        if ion not in images:
            continue
        shape = images[ion].shape
        detected, code = images[key], images[SOLVER[ion]]
        if (detected.shape != shape or detected.dtype != bool
                or code.shape != shape or code.dtype.name != "int16"):
            raise ValueError("Invalid oxygen detection or solver array")
        history[key] = quality_bytes.encode(np.packbits(detected).tobytes())
        history[SOLVER[ion]] = quality_bytes.encode(code.astype("<i2", copy=False).tobytes())
    expected = set(history)
    if O_TOTAL in images:
        expected.add(VALID)
    if CHECKS.intersection(images) != expected:
        raise ValueError("Incomplete oxygen checks")
    return history


def validate_inventory(info):
    order, meta = info["order"], info["metadata"]
    fields = oxygen_fields(meta["coverage"]["lines"]) if "TE_NII" in order else ()
    if (set(OXYGEN_NAMES).intersection(order) or set(SPECS).intersection(order) != set(fields)
            or set(SPECS).intersection(info["quality"] + info["masks"])
            or bool(fields) != (KEY in meta)):
        raise ValueError("Invalid oxygen inventory")
    if fields:
        start = order.index(BR24_FROM_NII[1]) + 1
        if tuple(order[start:start + len(fields)]) != fields:
            raise ValueError("Expected adjacent oxygen pairs following the inferred temperature")


def restore(images, meta, nitrogen):
    """Check each ion against its own temperature, detection and numerical solution."""
    history = meta.get(KEY)
    ions = [k for k in DETECTED if k in images]
    expected = {key for ion in ions for key in (DETECTED[ion], SOLVER[ion])}
    if not isinstance(history, dict) or set(history) != expected:
        raise ValueError("Invalid oxygen check history")
    template = images["TE_NII"]
    checks = {}
    for ion in ions:
        name, flag = DETECTED[ion], SOLVER[ion]
        data = quality_bytes.decode(history[name], (template.size + 7)//8, "oxygen detection")
        detected = np.unpackbits(np.frombuffer(data, dtype=np.uint8), count=template.size)
        checks[name] = detected.reshape(template.shape).astype(bool)
        data = quality_bytes.decode(history[flag], 2 * template.size, "oxygen solver events")
        code = np.frombuffer(data, dtype="<i2").reshape(template.shape).astype(np.int16, copy=False)
        if np.any(((code < 0) & (code != NOT_EVALUATED)) | (code > 511)):
            raise ValueError("Invalid oxygen solver code")
        checks[flag] = code
        t = images["TE_NII" if ion == O_PLUS else BR24_FROM_NII[0]]
        ok = checks[name] & np.isfinite(t) & (code >= 0) & ((code & (2 | 4)) == 0)
        if np.any(~np.isnan(images[ion][~ok])) or not np.all(np.isfinite(images[ion][ok]) & (images[ion][ok] > 0.)):
            raise ValueError(f"Inconsistent reported oxygen ion {ion}")
    if O_TOTAL in images:
        checks[VALID] = nitrogen["NII_TE_VALID"] & checks[DETECTED[O_PLUS]] & checks[DETECTED[O_DPLUS]]
        if not np.array_equal(images[O_TOTAL], oxygen_errors.total(images[O_PLUS], images[O_DPLUS]), equal_nan=True):
            raise ValueError("Inconsistent total oxygen abundance")
    empty = {}
    for key in (k for k in (O_PLUS, O_DPLUS, O_TOTAL) if k in images):
        accepted = np.isfinite(images[key])
        err = images[key + "_ERR"]
        if (np.any(np.isinf(err) | (err < 0.))
                or np.any(np.isfinite(err) & (~accepted | ~np.isfinite(images["TE_NII_ERR"])))):
            raise ValueError(f"Inconsistent oxygen uncertainty {key}")
        if key == O_TOTAL and np.any(np.isfinite(err) & (
                ~np.isfinite(images[O_PLUS + "_ERR"]) | ~np.isfinite(images[O_DPLUS + "_ERR"]))):
            raise ValueError("Total oxygen error requires both ionic uncertainties")
        empty[key] = int(np.count_nonzero(accepted & np.isnan(err)))
    if (meta["plasma"].get("oxygen_mc") != oxygen_errors.recipe()
            or meta["plasma"].get("oxygen_no_draws") != empty):
        raise ValueError("Invalid oxygen Monte Carlo recipe or missing uncertainty counts")
    for value in checks.values():
        value.flags.writeable = False
    return checks
