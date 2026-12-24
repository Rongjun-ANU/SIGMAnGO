"""Recover the resolved [S II] density checks from native gas 0.43 onwards."""

import numpy as np

from ..models.inputs import NOT_EVALUATED
from . import quality_bytes


FIELD = "NE_SII_FLAG"
OLD_FIELD = "NE_SII_SOLVER_FLAG"
KEY = "density_refinement"
EVENTS = "events_zlib_b64"
CHECKS = frozenset({"SII_DENSITY_VALID", "NE_SII_EXACT_HIDEN", "NE_SII_EXACT_FAILED",
                    "NE_SII_ERR_FALLBACK", "NE_SII_ERR_MISSING"})


def _validate(ne, flag):
    if (flag.dtype.name != "int16" or flag.shape != ne.shape or ne.ndim != 2
            or not np.array_equal(flag == NOT_EVALUATED, np.isnan(ne))
            or np.any((flag < 0) & (flag != NOT_EVALUATED)) or np.any(flag > 127)):
        raise ValueError("Invalid NE_SII_FLAG or density support")


def encode(images):
    """Save the refinement history and the solver bits on finite densities only."""
    if "NE_SII" not in images or FIELD not in images or OLD_FIELD in images:
        raise ValueError("Expected resolved NE_SII and NE_SII_FLAG")
    for name in CHECKS:
        if name not in images or images[name].dtype != bool or images[name].shape != images["NE_SII"].shape:
            raise ValueError(f"Expected aligned Boolean density mask {name}")
    ne, flag = images["NE_SII"], images[FIELD]
    _validate(ne, flag)
    # The seven solver bits fit in one byte. Repeated codes are common
    # in binned maps, including entire regions clipped at the same limit.
    codes = flag[np.isfinite(ne)].astype(np.uint8).tobytes()
    return {"attempted": np.flatnonzero(images["NE_SII_EXACT_HIDEN"]).tolist(),
            "failed": np.flatnonzero(images["NE_SII_EXACT_FAILED"]).tolist(),
            EVENTS: quality_bytes.encode(codes)}


def _restore_flag(ne, encoded):
    valid = np.isfinite(ne)
    count = int(valid.sum())
    data = quality_bytes.decode(encoded, count, "density solver events")
    flag = np.full(ne.shape, NOT_EVALUATED, dtype=np.int16)
    flag[valid] = np.frombuffer(data, dtype=np.uint8)
    return flag


def restore(images, metadata):
    """Recover masks and, since 0.44, the internal solver code before cuts."""
    ne, err = images["NE_SII"], images["NE_SII_ERR"]
    history = metadata.get(KEY)
    required = {"attempted", "failed"} if FIELD in images else {"attempted", "failed", EVENTS}
    if not isinstance(history, dict) or set(history) != required:
        raise ValueError("Missing or invalid density refinement history")
    flag = images[FIELD] if FIELD in images else _restore_flag(ne, history[EVENTS])
    _validate(ne, flag)

    def mask(indices):
        if (not isinstance(indices, list) or any(type(i) is not int or not 0 <= i < ne.size for i in indices)
                or any(i >= j for i, j in zip(indices, indices[1:]))):
            raise ValueError("Invalid density refinement indices")
        result = np.zeros(ne.shape, dtype=bool)
        result.flat[indices] = True
        return result

    attempted, failed = mask(history["attempted"]), mask(history["failed"])
    # Bit 1 records an exception. A nonphysical return can also fail without raising.
    raised = (flag >= 0) & ((flag & 1) != 0)
    if np.any((attempted & ~np.isfinite(ne)) | (failed & ~attempted) | (raised & ~failed)):
        raise ValueError("Inconsistent density refinement history")
    checks = dict(SII_DENSITY_VALID=(images["SII6716_FLAG"] == 1) & (images["SII6730_FLAG"] == 1),
                  NE_SII_EXACT_HIDEN=attempted, NE_SII_EXACT_FAILED=failed,
                  NE_SII_ERR_FALLBACK=(flag >= 0) & ((flag & 96) != 0),
                  NE_SII_ERR_MISSING=np.isfinite(ne) & np.isnan(err))
    if FIELD not in images:
        checks[FIELD] = flag
    for values in checks.values():
        values.flags.writeable = False
    return checks
