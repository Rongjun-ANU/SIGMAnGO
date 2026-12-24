"""Report the [N II] temperature and K25 pairs and recover their checks."""

import numpy as np

from ..metallicity.direct_method import k25_in_range, k25_measurements
from ..models.inputs import NOT_EVALUATED
from . import quality_bytes


KEY = "nii_temperature"
FIELDS = ("TE_NII", "TE_NII_ERR")
SOLVER = "TE_NII_SOLVER_FLAG"
SUM = "NII6548_6583_DETECTED"
CHECKS = frozenset({SOLVER, SUM, "COMMON_TE", "NII_TE_VALID"})
K25_FIELDS = ("O_H_NII_K25", "O_H_NII_K25_ERR")
K25_RANGE = "NII_K25_IN_RANGE"
K25_VALID = "NII_K25_VALID"
K25_CHECKS = frozenset({K25_RANGE, K25_VALID})
# Existing reporting interval in gas 0.45. The K25 abundance has its own cut.
LIMITS = (1000., 30000.)


def _support(valid, flag, *, joint=False):
    if (flag.dtype.name != "int16" or flag.shape != valid.shape or valid.ndim != 2
            or np.any((flag < 0) & (flag != NOT_EVALUATED)) or np.any(flag > 511)):
        raise ValueError("Invalid [N II] temperature solver code")
    # Successful scalar retries remain usable. A partial quadrature sum
    # can survive a missing input error or a failed perturbation.
    accepted = valid & (flag >= 0) & ((flag & (2 | 4 | 8)) == 0)
    if joint:
        # Finite-difference endpoints still describe the downstream
        # calculations. They do not govern the independent MC error.
        return accepted, accepted
    complete = accepted & ((flag & (16 | 32 | 64 | 256)) == 0)
    return accepted, complete


def report(images, *, joint=False, k25=False):
    """Filter the output pairs after the other plasma calculations."""
    if not {*FIELDS, *CHECKS} <= images.keys():
        raise ValueError("Incomplete [N II] temperature inputs")
    t, err = (images[k] for k in FIELDS)
    for name in CHECKS - {SOLVER}:
        if images[name].dtype != bool or images[name].shape != t.shape:
            raise ValueError(f"Invalid temperature selection {name}")
    flag = images[SOLVER]
    accepted, complete = _support(images["NII_TE_VALID"], flag, joint=joint)
    reported = dict(TE_NII=np.where(accepted, t, np.nan),
                    TE_NII_ERR=np.where(complete & np.isfinite(err), err, np.nan))
    # The observed doublet sum has its own detection test. Its result
    # cannot be inferred from the individual line flags.
    history = dict(solver=quality_bytes.encode(flag.astype("<i2", copy=False).tobytes()),
                   nebular_sum=quality_bytes.encode(np.packbits(images[SUM]).tobytes()))
    if k25:
        if not {*K25_FIELDS, *K25_CHECKS} <= images.keys():
            raise ValueError("Incomplete K25 inputs")
        in_range, valid = images[K25_RANGE], images[K25_VALID]
        if (in_range.dtype != bool or valid.dtype != bool or not np.array_equal(in_range, k25_in_range(t))
                or not np.array_equal(valid, in_range & images["NII_TE_VALID"])):
            raise ValueError("Inconsistent K25 selections")
        # A weak fit can be in range even where the reported temperature
        # is NaN. Preserve this independent test before the detection cut.
        history["k25_in_range"] = quality_bytes.encode(np.packbits(in_range).tobytes())
        reported.update({key: np.where(valid, images[key], np.nan) for key in K25_FIELDS})
    return reported, history


def restore(images, metadata, *, joint=False, k25=False):
    """Restore selections before applying the solver and any BPT region cut."""
    common = np.isfinite(images["NE_SII"])
    for line in ("HA6562", "HB4861", "SII6716", "SII6730"):
        common &= images[line + "_FLAG"] == 1
    common.flags.writeable = False
    checks = {"COMMON_TE": common}
    if "TE_NII" not in images:  # A spectrum can cover only [S III].
        return checks
    history = metadata.get(KEY)
    expected = {"solver", "nebular_sum"}
    if k25:
        expected.add("k25_in_range")
    if not isinstance(history, dict) or set(history) != expected:
        raise ValueError("Invalid [N II] temperature history")
    t, err = (images[k] for k in FIELDS)
    codes = quality_bytes.decode(history["solver"], 2 * t.size, "temperature solver events")
    flag = np.frombuffer(codes, dtype="<i2").reshape(t.shape).astype(np.int16, copy=False)
    packed = quality_bytes.decode(history["nebular_sum"], (t.size + 7) // 8, "nebular sum detection")
    detected = np.unpackbits(np.frombuffer(packed, dtype=np.uint8), count=t.size).reshape(t.shape).astype(bool)
    valid = common & (images["NII5754_FLAG"] == 1) & detected
    accepted, complete = _support(valid, flag, joint=joint)
    if (not np.array_equal(np.isfinite(t), accepted) or np.any((t < LIMITS[0]) | (t > LIMITS[1]))
            or not np.isnan(err[~complete]).all() or np.any(np.isinf(err) | (err < 0.))):
        raise ValueError("Inconsistent reported [N II] temperature or uncertainty")
    if joint:
        count = metadata["plasma"].get("nitrogen_no_draws")
        if type(count) is not int or count != np.count_nonzero(accepted & np.isnan(err)):
            raise ValueError("Inconsistent [N II] Monte Carlo error coverage")
    checks.update({SUM: detected, SOLVER: flag, "NII_TE_VALID": valid})
    if k25:
        packed = quality_bytes.decode(history["k25_in_range"], (t.size + 7) // 8, "K25 temperature interval")
        in_range = np.unpackbits(np.frombuffer(packed, dtype=np.uint8), count=t.size).reshape(t.shape).astype(bool)
        eligible = valid & in_range
        if not np.array_equal(eligible, k25_in_range(t)):
            raise ValueError("Inconsistent K25 temperature interval")
        for name, values in zip(K25_FIELDS, k25_measurements(t, err), strict=True):
            if not np.array_equal(images[name], np.where(eligible, values, np.nan), equal_nan=True):
                raise ValueError(f"Inconsistent K25 measurement {name}")
        checks.update({K25_RANGE: in_range, K25_VALID: eligible})
    for values in checks.values():
        values.flags.writeable = False
    return checks
