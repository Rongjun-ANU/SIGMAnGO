"""Private calculation products. One named image per quantity and explicit masks."""

from dataclasses import dataclass, field
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from ..coverage import BR24_FROM_NII, FIELD_METHOD, LEGACY_NII_CHAIN, O_PLUS, O_DPLUS, O_TOTAL
from ..ew import ERROR_METHOD as EW_ERROR_METHOD
from ..geometry import check_grid
from ..metallicity import c20_maps, curti20, nitrogen_errors, strong_line_errors, strong_lines
from ..metallicity.direct_method import (BR24_NII_LIMITS, K25_INTERCEPT, K25_LIMITS, K25_SLOPE,
                                         SOLVER_FLAGS, br24_from_nii)
from ..models.inputs import NOT_EVALUATED
from ..modules import ARCHIVE_NAMES, archive_family, canonical_module, nebular_settings
from ..nebular.bpt import positive_errors
from ..nebular.extinction import FLOOR_DRAWS, FLOOR_SEED
from ..nebular.sfr import halpha_luminosity, sfr_fractional_error
from ..regions import (BPT_CODES, BPT_LINES, BPT_MASKS, bpt_selections,
                       measured_bpt_ratios, scheme1_domain, scheme2_domain, sfr_upper)
from ..surveys.mauve import NGIST_VERSION, Run
from .inputs import require_file
from .legacy import celestial
from .native_layout import (C20_PAIRS, C20_SPECS, EW_MEASUREMENTS, GAS_ALIASES, GAS_ERROR_SPECS,
                            GAS_REDDENING_NAMES, SFR_ERROR_SPECS, SFR_MAPS, SFR_PAIRS,
                            STRONG_ABUNDANCES, STRONG_ERROR_SPECS, STRONG_PAIRS,
                            corrected_line_pairs, ew_layout, field_spec, verify_gas_order)
from .provenance import digest, fingerprint
from .schema import imported_gas_name, load_schema
from . import (bpt_errors, density_flags, ew_counts, ew_primary, gas_primary, jy22_flags, line_flags, nb_flags,
               oxygen_flags, pyqz_flags, stellar, temperature_flags)

PROFILE = "FRESH-1"
EW_SCHEMA = "0.6"
EW_PRIMARY_VERSIONS = ("0.5", EW_SCHEMA)
EW_ERROR_VERSIONS = ("0.4", *EW_PRIMARY_VERSIONS)
EW_COUNT_VERSIONS = ("0.2", "0.3", *EW_ERROR_VERSIONS)
EW_ORDERS = {"0.3": ("CONT_HA_MEAN", "PROXY_EWHA"), **dict.fromkeys(EW_ERROR_VERSIONS, EW_MEASUREMENTS)}
GAS_SCHEMA = gas_primary.NEBULAR_SCHEMA
GAS_TEMPERATURE_HEADER_VERSIONS = ("0.57", *gas_primary.NEBULAR_VERSIONS)
GAS_DENSITY_HEADER_VERSIONS = ("0.56", *GAS_TEMPERATURE_HEADER_VERSIONS)
GAS_MODEL_HEADER_VERSIONS = ("0.55", *GAS_DENSITY_HEADER_VERSIONS)
GAS_STRONG_HEADER_VERSIONS = ("0.54", *GAS_MODEL_HEADER_VERSIONS)
GAS_DETECTION_HEADER_VERSIONS = ("0.53", *GAS_STRONG_HEADER_VERSIONS)
GAS_GEOMETRY_VERSIONS = ("0.52", *GAS_DETECTION_HEADER_VERSIONS)
GAS_PRIMARY_VERSIONS = ("0.51", *GAS_GEOMETRY_VERSIONS)
GAS_OXYGEN_VERSIONS = ("0.50", *GAS_PRIMARY_VERSIONS)
GAS_BR24_FROM_NII_VERSIONS = ("0.48", "0.49", *GAS_OXYGEN_VERSIONS)
GAS_K25_VERSIONS = ("0.47", *GAS_BR24_FROM_NII_VERSIONS)
GAS_NII_MC_VERSIONS = ("0.46", *GAS_K25_VERSIONS)
GAS_NII_TEMPERATURE_VERSIONS = ("0.45", *GAS_NII_MC_VERSIONS)
GAS_INTERNAL_DENSITY_VERSIONS = ("0.44", *GAS_NII_TEMPERATURE_VERSIONS)
GAS_DENSITY_FLAG_VERSIONS = ("0.43", *GAS_INTERNAL_DENSITY_VERSIONS)
GAS_PLASMA_SN_VERSIONS = ("0.42", *GAS_DENSITY_FLAG_VERSIONS)
GAS_SII_COVARIANCE_VERSIONS = ("0.41", *GAS_PLASMA_SN_VERSIONS)
GAS_CAPPED_DENSITY_VERSIONS = ("0.40", *GAS_SII_COVARIANCE_VERSIONS)
GAS_BOUNDED_DENSITY_VERSIONS = ("0.39", *GAS_CAPPED_DENSITY_VERSIONS)
GAS_DENSITY_LIMIT_VERSIONS = ("0.38", *GAS_BOUNDED_DENSITY_VERSIONS)
GAS_DENSITY_PAIR_VERSIONS = ("0.37", *GAS_DENSITY_LIMIT_VERSIONS)
GAS_JY22_Q_VERSIONS = ("0.36", *GAS_DENSITY_PAIR_VERSIONS)
GAS_JY22_ERROR_VERSIONS = ("0.35", *GAS_JY22_Q_VERSIONS)
GAS_JY22_REPORT_VERSIONS = ("0.34", *GAS_JY22_ERROR_VERSIONS)
GAS_NB_ERROR_VERSIONS = ("0.33", *GAS_JY22_REPORT_VERSIONS)
GAS_NB_MODE_VERSIONS = ("0.32", *GAS_NB_ERROR_VERSIONS)
GAS_NB_REPORT_VERSIONS = ("0.31", *GAS_NB_MODE_VERSIONS)
GAS_PYQZ_REPORT_VERSIONS = ("0.30", *GAS_NB_REPORT_VERSIONS)
GAS_JOINT_VERSIONS = ("0.28", "0.29", *GAS_PYQZ_REPORT_VERSIONS)
GAS_STRONG_ERROR_VERSIONS = ("0.27", *GAS_JOINT_VERSIONS)
GAS_SN_VERSIONS = ("0.26", *GAS_STRONG_ERROR_VERSIONS)
GAS_SFR_ERROR_VERSIONS = ("0.25", *GAS_SN_VERSIONS)
GAS_SFR_MAP_VERSIONS = ("0.24", *GAS_SFR_ERROR_VERSIONS)
GAS_BPT_FLOOR_VERSIONS = ("0.23", *GAS_SFR_MAP_VERSIONS)
GAS_BPT_COVARIANCE_VERSIONS = ("0.22", *GAS_BPT_FLOOR_VERSIONS)
GAS_FLOOR_MC_VERSIONS = ("0.21", *GAS_BPT_COVARIANCE_VERSIONS)
GAS_BALMER_COVARIANCE_VERSIONS = ("0.20", *GAS_FLOOR_MC_VERSIONS)
GAS_PAIRED_VERSIONS = ("0.19", *GAS_BALMER_COVARIANCE_VERSIONS)
GAS_REDDENING_VERSIONS = ("0.18", *GAS_PAIRED_VERSIONS)
GAS_FINAL_CUT_VERSIONS = ("0.17", *GAS_REDDENING_VERSIONS)
GAS_PP04_VERSIONS = ("0.16", *GAS_FINAL_CUT_VERSIONS)
GAS_M13_VERSIONS = ("0.15", *GAS_PP04_VERSIONS)
GAS_N06_VERSIONS = ("0.14", *GAS_M13_VERSIONS)
GAS_PG16_VERSIONS = ("0.13", *GAS_N06_VERSIONS)
GAS_D16_VERSIONS = ("0.12", *GAS_PG16_VERSIONS)
GAS_STRONG_VERSIONS = ("0.11", *GAS_D16_VERSIONS)
GAS_INDIVIDUAL_VERSIONS = ("0.10", *GAS_STRONG_VERSIONS)
GAS_COMBINED_VERSIONS = ("0.9", *GAS_INDIVIDUAL_VERSIONS)
GAS_LINE_VERSIONS = ("0.8", *GAS_COMBINED_VERSIONS)
GAS_BPT_VERSIONS = ("0.7", *GAS_LINE_VERSIONS)
GAS_MODEL_VERSIONS = ("0.6", *GAS_BPT_VERSIONS)
GAS_SFR_VERSIONS = ("0.5", *GAS_MODEL_VERSIONS)
INDEX_LIMITS = {"O_H_" + method: limits for method, limits in strong_lines.RANGES.items()}
INDEX_VERSIONS = {"M13": GAS_M13_VERSIONS, "PP04": GAS_PP04_VERSIONS}
GAS_FOOTPRINT_MASKS = frozenset({"KEEP", "VALID_BIN"})
GAS_INTERNAL_03 = GAS_FOOTPRINT_MASKS | {"NONHII", "NONSF"}
GAS_INTERNAL_04 = GAS_INTERNAL_03 | {"UNCLASSIFIED1", "UNCLASSIFIED2"}
GAS_INTERNAL_05 = GAS_INTERNAL_04 | {"UPPER", "SUBSTITUTED"}
MODEL_STATUS_SOURCES = {
    "MODEL_CORR_INPUT_OK": ("NB_VALID", "PYQZ_VALID"),
    "MODEL_RAW_INPUT_OK": ("JY22_VALID",),
}
GAS_INTERNAL_06 = GAS_INTERNAL_05 | frozenset(MODEL_STATUS_SOURCES)
UPSTREAM_BPT = ("NII_HA_BPT", "SII_HA_BPT")
GAS_INTERNAL_07 = GAS_INTERNAL_06 | {*BPT_MASKS, "HA_SFR_INPUT", *BPT_CODES, *UPSTREAM_BPT}
GAS_INTERNAL_08 = GAS_INTERNAL_07 | line_flags.MASKS
C20_STORED = frozenset({"O_H_COMBINED_C20", "O_H_COMBINED_C20_ERR",
                        "COMBINED_C20_SCATTER", "COMBINED_C20_NMETHOD"})
C20_INTERNAL = frozenset({"COMBINED_C20_METHOD", "O_H_COMBINED_C20_VALID",
                          "COMBINED_C20_IVAR_ERR", "COMBINED_C20_FORMAL_ERR",
                          *(f"C20_{name}_WEIGHT" for name in curti20.METHODS)})
GAS_INTERNAL_09 = GAS_INTERNAL_08 | C20_INTERNAL
C20_INDIVIDUAL_QUALITY = frozenset({
    *(f"C20_{name}_NROOT" for name in curti20.METHODS),
    *(f"{key}_VALID" for key in curti20.ABUNDANCE_KEYS),
    *(f"C20_{name}_INPUT_OK" for name in ("O3N2", "O3S2_RS32", "R3", "N2", "S2")),
})
GAS_INTERNAL_010 = GAS_INTERNAL_09 | C20_INDIVIDUAL_QUALITY
GAS_INTERNAL_011 = GAS_INTERNAL_010 | strong_lines.QUALITY_KEYS
GAS_INTERNAL_024 = GAS_INTERNAL_011 | {"L_HA"}
GAS_INTERNAL_029 = GAS_INTERNAL_024 | pyqz_flags.INTERNAL
GAS_INTERNAL_030 = GAS_INTERNAL_024 | pyqz_flags.QUALITY
GAS_INTERNAL_031 = GAS_INTERNAL_030.union(nb_flags.STATUS)
GAS_INTERNAL_033 = GAS_INTERNAL_031 | {"NB_NLOCALMAX"}
GAS_INTERNAL_036 = GAS_INTERNAL_033.union(jy22_flags.QUALITY)
GAS_INTERNAL_037 = GAS_INTERNAL_036 | {"NE_SII_ALL", "NE_SII_FILLED"}
DENSITY_LIMIT_MASKS = frozenset({"NE_SII_FIXED20", "NE_SII_FLOOR", "NE_SII_CEILING"})
GAS_INTERNAL_038 = GAS_INTERNAL_037 | DENSITY_LIMIT_MASKS
GAS_INTERNAL_043 = GAS_INTERNAL_038 | density_flags.CHECKS
GAS_INTERNAL_044 = GAS_INTERNAL_043 | {density_flags.FIELD}
GAS_INTERNAL_045 = GAS_INTERNAL_044 | temperature_flags.CHECKS
GAS_INTERNAL_047 = GAS_INTERNAL_045 | temperature_flags.K25_CHECKS
GAS_INTERNAL_FIELDS = GAS_INTERNAL_047 | oxygen_flags.CHECKS
def _signed_quality(key, data):
    return data.dtype.kind == "i" and (key.startswith(("PYQZ_", "NB_", "JY22_"))
                                       or key in BPT_CODES or key in SOLVER_FLAGS
                                       or key in (density_flags.OLD_FIELD, "PG16_LOG_INF"))


def _describe_quality(header, key):
    if key in line_flags.FLAGS:
        header.add_comment("1 detected, 0 usable non-detection, NaN missing or invalid.")
        header.add_comment("Observed F and error E must be finite with E > 0.")
        header.add_comment("Detection requires observed F/E >= CUT_SN. No flux floor.")
    elif key == "BALMER":
        header.add_comment("Both observed H-alpha and H-beta require F/E >= CUT_SN")
        header.add_comment("and F >= CUT_FLUX. Individual line flags omit this flux floor.")
    elif key == "SFR_UPPER":
        header.add_comment("1 = Treat finite SFR_HA outside HII as an upper limit.")
        header.add_comment("Includes unclassified and Balmer non-detected spaxels.")
        header.add_comment("Analysis convention. No confidence level. Missing SFR gives 0.")
    elif key == "HII+COMP":
        header.add_comment("Scheme 1 (SF). [N II] centre H II-like or composite.")
        header.add_comment("[S II] centre H II-like. BPT case and offset cuts apply.")
    elif key == "HII":
        header.add_comment("Scheme 2. NII centre H II-like, all NII offsets H II or composite.")
        header.add_comment("All SII offsets H II-like. BPT case cuts apply.")
    elif key in SOLVER_FLAGS:
        header.add_comment("Bits 1 retry, 2 exception, 4 invalid solution, 8 Te out of bounds.")
        header.add_comment("16 missing error. 32,64 nonfinite low, high. 128,256 endpoint")
        header.add_comment("retry, exception. Test nonnegative flags before bit operations.")
    elif key == "PG16_LOG_INF":
        header.add_comment("log10(1.34 NII6583/HB4861) is +inf (1), -inf (-1), else 0.")
    elif key in ("PG16_LOWER", "PG16_UPPER"):
        op = "<" if key.endswith("LOWER") else ">="
        header.add_comment(f"Finite log10(1.34 NII6583/HB4861) {op} -0.6. See PG16_LOG_INF.")
    elif key.startswith("C20_") and key.endswith("_INPUT_OK"):
        header.add_comment("Required fluxes and errors pass input cuts before root selection.")
    elif key.endswith("_INPUT_OK") and not key.startswith("MODEL_"):
        header.add_comment("Required fluxes and any diagnostic range before abundance cut.")


PLASMA_COMMENTS = {
    "NE_SII": "Positive corrected pairs clipped to NEFLOOR and NEMAX.",
    "NE_SII_ERR": "Larger absolute change from NE_SII at clipped R +/- sigma_R.",
    "TE_NII": "Detected inputs and accepted [N II] solution. No BPT cut.",
    "TE_NII_ERR": "Max(Te-P16,P84-Te) in K. NaN if rejected or no finite draw.",
    "OIII4959_5007_DETECTED": "Observed [O III] sum S/N >= CUT_SN. No flux floor.",
    "OII7325_DETECTED": "Observed red [O II] sum S/N >= CUT_SN. No flux floor.",
    "O_H_NII_K25": "Kreckel et al. (2025), Eq. 1. K25MIN <= TE_NII <= K25MAX.",
    "O_H_NII_K25_ERR": "abs(K25SLOP) * TE_NII_ERR / 10000. Excludes calibration errors.",
    "NII_OII7325_VALID": "NII_TE_VALID and detected [O II] and [O III] sums. Check ions.",
    "TE_OIII_FROM_NII_BR24": "Inferred via S III. Brazzini et al. (2024), Eqs. 1 and B.1.",
    "TE_OIII_FROM_NII_BR24_ERR": "0.976 * TE_NII_ERR. Excludes coefficient errors and intrinsic scatter.",
    O_PLUS: "O+/H+ from red [O II], H-beta, NE_SII and measured TE_NII.",
    O_DPLUS: "O++/H+ from [O III], H-beta, NE_SII and TE_OIII_FROM_NII_BR24.",
    O_TOTAL: "12 + log10(O+/H+ + O++/H+). Requires both reported ions.",
}


def _bpt_inputs(images, masks, version, rv, metadata):
    """Recover both uncertainty prescriptions without drawing new samples."""
    try:
        corrected = {k: (images[k + "_FLUX_CORR"], images[k + "_FLUX_ERR_CORR"]) for k in BPT_LINES}
    except KeyError as exc:
        raise ValueError(f"Missing BPT input {exc.args[0]}") from exc
    errors = zero = detected = None
    if version in GAS_BPT_COVARIANCE_VERSIONS:
        for key in ("GAS_E_BV", "GAS_E_BV_ERR", *corrected_line_pairs(BPT_LINES)):
            if key not in images or images[key].dtype.name != "float64":
                raise ValueError(f"Expected full-precision BPT input {key}")
        errors = positive_errors(corrected, images["GAS_E_BV"], rv, ebv_error=images["GAS_E_BV_ERR"])
    if version in GAS_BPT_FLOOR_VERSIONS:
        try:
            detected = {k: masks[k + "_DETECTED"] for k in BPT_LINES}
        except KeyError as exc:
            raise ValueError(f"Missing BPT input {exc.args[0]}") from exc
        zero = bpt_errors.decode(metadata, images["GAS_E_BV"], detected, balmer=masks["BALMER"])
    return corrected, errors, zero, detected


def reconstruct_bpt_diagnostics(images, masks, *, version=GAS_SCHEMA, rv=4.05, metadata=None):
    """Rebuild both diagrams from the saved measurements and raw comparisons."""
    corrected, errors, zero, detected = _bpt_inputs(images, masks, version, rv, metadata)
    try:
        good = {k: masks[k + "_GOOD"] for k in BPT_LINES}
        bad = {k: masks[k + "_BAD"] for k in ("NII6583", "OIII5006")}
    except KeyError as exc:
        raise ValueError(f"Missing BPT input {exc.args[0]}") from exc
    regions, classes, diagnostics = bpt_selections(corrected, good, bad, ratio_errors=errors,
                                                   floor_errors=zero, detected=detected)
    for key, expected in classes.items():
        if key not in images or images[key].dtype.name != "int16" or not np.array_equal(images[key], expected):
            raise ValueError(f"Inconsistent BPT class {key}")
    for key in ("BALMER", "HII", "SF"):
        name = GAS_ALIASES.get(key, key)
        if name not in masks or not np.array_equal(masks[name], regions[key]):
            raise ValueError(f"Inconsistent BPT selection {name}")
    for values in diagnostics.values():
        values.flags.writeable = False
    return diagnostics


def reconstruct_model_masks(images):
    """Recover eligibility from signed VALID codes, including failed fits (0)."""
    recovered = {}
    for name, sources in MODEL_STATUS_SOURCES.items():
        for key in sources:
            if key not in images:
                continue
            status = images[key]
            if (status.ndim != 2 or status.dtype.kind != "i"
                    or not np.isin(status, (NOT_EVALUATED, 0, 1)).all()):
                raise ValueError(f"Invalid signed model status {key}")
            eligible = status != NOT_EVALUATED
            if name in recovered and not np.array_equal(eligible, recovered[name]):
                raise ValueError(f"Model statuses disagree on {name}")
            eligible.flags.writeable = False
            recovered[name] = eligible
    return recovered


def _check_plasma_detections(images, masks):
    """Cross-check the native selections from observed line flags and sum tests."""
    def detected(line):
        return images[line + "_FLAG"] == 1

    def check(name, expected):
        if name not in masks or not np.array_equal(masks[name], expected):
            raise ValueError(f"Inconsistent plasma selection {name}")

    pair = detected("SII6716") & detected("SII6730")
    check("SII_DENSITY_VALID", pair)
    if "COMMON_TE" not in masks and "NII_TE_VALID" not in masks and "SIII_TE_VALID" not in masks:
        return
    common = pair & detected("HA6562") & detected("HB4861") & np.isfinite(images["NE_SII"])
    check("COMMON_TE", common)
    if "NII_TE_VALID" in masks:
        check("NII_TE_VALID", common & detected("NII5754") & masks["NII6548_6583_DETECTED"])
    if "SIII_TE_VALID" in masks:
        check("SIII_TE_VALID", common & detected("SIII6312") & detected("SIII9068"))
    if "NII_OII7325_VALID" in masks:
        oxygen = masks["NII_TE_VALID"] & masks["OII7325_DETECTED"] & masks["OIII4959_5007_DETECTED"]
        check("NII_OII7325_VALID", oxygen)
        if "BR24_DIRECT_VALID" in masks:
            check("BR24_DIRECT_VALID", oxygen & masks["SIII_TE_VALID"])


def reconstruct_density_limits(images, plasma):
    """Recover density boundaries before any detection or regional cuts."""
    for key in ("NE_SII", "SII6716_FLUX_CORR", "SII6730_FLUX_CORR"):
        if key not in images or images[key].dtype.name != "float64":
            raise ValueError(f"Expected full-precision density input {key}")
    r20, limit = plasma["lookup_max_ratio"], plasma["low_density_ratio"]
    if not (0. < r20 < limit < np.inf and plasma["floor_cm3"] == 20.):
        raise ValueError("Invalid [S II] density limits")
    a, b = images["SII6716_FLUX_CORR"], images["SII6730_FLUX_CORR"]
    at_minimum = images["NE_SII"] == plasma["floor_cm3"]
    if a.shape != b.shape or a.shape != at_minimum.shape:
        raise ValueError("Misaligned [S II] density inputs")
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        ratio = a / b
    valid = (a > 0) & (b > 0) & np.isfinite(ratio)
    floor = valid & (ratio >= r20) & (ratio < limit)
    # A below-minimum return from the exact solver also forces 20. Its
    # input is outside the lookup plateau, so the stored density resolves it.
    fixed = valid & ((ratio >= limit) | ((ratio < r20) & at_minimum))
    if not np.array_equal(fixed | floor, at_minimum):
        raise ValueError("Inconsistent [S II] density at the low-density boundary")
    fixed.flags.writeable = floor.flags.writeable = False
    masks = {"NE_SII_FIXED20": fixed, "NE_SII_FLOOR": floor}
    if plasma.get("density_bounds") == "clip":
        rmin, maximum = plasma["lookup_min_ratio"], plasma["lookup_max_density_cm3"]
        if not (0. < rmin < r20 and plasma["floor_cm3"] < maximum < np.inf):
            raise ValueError("Invalid [S II] density limits")
        ceiling = valid & (ratio > 0.) & (ratio <= rmin)
        if not np.array_equal(valid & (ratio > 0.), np.isfinite(images["NE_SII"])) or np.any(
                ceiling & (images["NE_SII"] != maximum)):
            raise ValueError("Inconsistent [S II] density at the high-density boundary")
        ceiling.flags.writeable = False
        masks["NE_SII_CEILING"] = ceiling
    return masks


def reconstruct_strong_lines(images, *, version=GAS_SCHEMA):
    """Restore the checks without repeating the N06 polynomial inversion."""
    for key in (*strong_lines.ABUNDANCE_KEYS, *(k + "_FLUX_CORR" for k in BPT_LINES)):
        if key not in images or images[key].dtype.name != "float64":
            raise ValueError(f"Expected full-precision strong-line input {key}")
    fluxes = {k: images[k + "_FLUX_CORR"] for k in BPT_LINES}
    d16 = strong_lines.D16_RANGE if version in GAS_D16_VERSIONS else strong_lines.LEGACY_RANGE
    pg16 = strong_lines.PG16_SCAL_RANGE if version in GAS_PG16_VERSIONS else strong_lines.LEGACY_RANGE
    recovered = strong_lines.recover_quality(fluxes, images, d16_range=d16, pg16_range=pg16,
                                            legacy_n06=version not in GAS_N06_VERSIONS,
                                            legacy_m13=version not in GAS_M13_VERSIONS,
                                            legacy_pp04=version not in GAS_PP04_VERSIONS,
                                            apply_final_cut=version in GAS_FINAL_CUT_VERSIONS)
    if version in GAS_SN_VERSIONS:
        detected = {k: images[k + "_FLAG"] == 1 for k in BPT_LINES}
        strong_lines.require_detections(recovered, detected)
    for key in strong_lines.ABUNDANCE_KEYS:
        if not np.array_equal(np.isnan(images[key]), ~recovered[key + "_VALID"]):
            raise ValueError(f"Unmasked rejected strong-line value in {key}")
    for values in recovered.values():
        values.flags.writeable = False
    return recovered


def _check_strong_errors(images, metadata):
    """Validate the seven errors without resampling any fitted lines."""
    counts = metadata.get("strong_line_no_draws")
    if not isinstance(counts, dict) or set(counts) != set(strong_lines.ABUNDANCE_KEYS):
        raise ValueError("Missing strong-line draw counts")
    for key in strong_lines.ABUNDANCE_KEYS:
        error = images[key + "_ERR"]
        accepted = np.isfinite(images[key])
        if (type(counts[key]) is not int or np.any(np.isinf(error) | (error < 0.))
                or np.any(~accepted & ~np.isnan(error))
                or np.count_nonzero(accepted & np.isnan(error)) != counts[key]):
            raise ValueError(f"Inconsistent measurement error for {key}")


def original_c20_prior(images, version):
    """Since 0.12 the displayed D16 interval differs from the v1 branch prior."""
    if version in GAS_D16_VERSIONS:
        return strong_lines.unmasked_d16({k: images[k + "_FLUX_CORR"] for k in BPT_LINES})
    return images["O_H_D16"]


def reconstruct_individual_c20(images, *, version=GAS_SCHEMA, masks=None):
    """Recover all 17 checks. Only v1 files use a D16 branch prior."""
    keys = [line + suffix for line in BPT_LINES for suffix in ("_FLUX_CORR", "_FLUX_ERR_CORR")]
    revised = version in GAS_JOINT_VERSIONS
    for key in (*keys, *(C20_PAIRS if revised else ("O_H_D16",))):
        if key not in images or images[key].dtype.name != "float64":
            raise ValueError(f"Expected full-precision individual C20 input {key}")
    corrected = {k: (images[k + "_FLUX_CORR"], images[k + "_FLUX_ERR_CORR"]) for k in BPT_LINES}
    if revised:
        recovered = c20_maps.individual_checks(corrected, images if masks is None else masks, images)
    else:
        recovered = curti20.individual_v1(corrected, original_c20_prior(images, version), quality_only=True)
    if recovered.keys() != C20_INDIVIDUAL_QUALITY:
        raise ValueError("Unexpected individual C20 quality inventory")
    for values in recovered.values():
        values.flags.writeable = False
    return recovered


def _check_joint_c20(images):
    """Check reported pairs and exact singleton copies without repeating the refits."""
    value, error = (images[name] for name in c20_maps.MEASUREMENTS[:2])
    count = images["COMBINED_C20_NMETHOD"]
    good = np.isfinite(value)
    lo, hi = curti20.Z_RANGE
    if (count.dtype.name != "int16" or np.any((count < 0) | (count > 4))
            or np.any((count > 0) != good)
            or np.any(~good & ~(np.isnan(value) & np.isnan(error)))
            or np.any(good & ~(np.isfinite(error) & (error >= 0.) & (value > lo) & (value <= hi)))
            or np.any((count > 1) & (value >= hi))):
        raise ValueError("Inconsistent joint C20 abundance, error or count")
    unmatched = count == 1
    for method in curti20.LOG_RATIO_RMS:
        key = f"O_H_{method}_C20"
        unmatched &= ~((value == images[key]) & (error == images[key + "_ERR"]))
    if unmatched.any():
        raise ValueError("Joint C20 singleton differs from every individual pair")
    return good


def reconstruct_combined_c20(images, *, version=GAS_SCHEMA):
    """Recompute weighted fields and distinguish their support from joint results."""
    for base in curti20.ABUNDANCE_KEYS:
        for key in (base, base + "_ERR"):
            if key not in images or images[key].dtype.name != "float64":
                raise ValueError(f"Expected full-precision C20 input {key}")
    recovered = curti20.combined_images(images)
    revised = version in GAS_JOINT_VERSIONS
    if revised:
        strong_lines.restore_root_endpoints(recovered["O_H_COMBINED_C20"])
        recovered["O_H_COMBINED_C20_WEIGHTED_VALID"] = recovered.pop("O_H_COMBINED_C20_VALID")
        recovered["O_H_COMBINED_C20_VALID"] = _check_joint_c20(images)
    for original in C20_STORED:
        expected = recovered.pop(original)
        key = original.replace("COMBINED_C20", "COMBINED_C20_WEIGHTED") if revised else original
        if (key not in images or images[key].dtype.name != expected.dtype.name
                or not np.array_equal(images[key], expected, equal_nan=True)):
            raise ValueError(f"Inconsistent combined C20 field {key}")
    for values in recovered.values():
        values.flags.writeable = False
    return recovered


def _stored_model_masks(names, metadata, *, version=None):
    """Single-model comparison files still need the other input selection."""
    present = set(names)
    if ((version == "0.29" and "PYQZ_FLAG" in present)
            or (version in GAS_PYQZ_REPORT_VERSIONS and pyqz_flags.RUNS in metadata)):
        present.add("PYQZ_VALID")
    if version in GAS_NB_REPORT_VERSIONS and nb_flags.RUNS in metadata:
        present.add("NB_VALID")
    if version in GAS_JY22_REPORT_VERSIONS and jy22_flags.RUNS in metadata:
        present.add("JY22_VALID")
    if "models" in metadata:
        for sources in MODEL_STATUS_SOURCES.values():
            if not present.issuperset(sources):
                raise ValueError("Missing model status in complete gas product")
    return {k for k, sources in MODEL_STATUS_SOURCES.items() if present.isdisjoint(sources)}


class _GasImages(dict):
    """Resolve aliases and derived images while listing only physical HDUs."""

    def __init__(self, images, aliases, derived):
        super().__init__(images)
        self._aliases = aliases
        self._derived = derived

    def __getitem__(self, key):
        key = self._aliases.get(key, key)
        if key in self._derived:
            return self._derived[key]
        return super().__getitem__(key)

    def __contains__(self, key):
        key = self._aliases.get(key, key)
        return key in self._derived or super().__contains__(key)

    def get(self, key, default=None):
        return self[key] if key in self else default


def _ha_sfr_input(images, masks, provenance):
    if "HA_SFR_INPUT" in images:
        return images["HA_SFR_INPUT"]
    # Since schema 0.5 EBVND=0 leaves observed Hα intact outside BALMER.
    flux = images["HA6562_FLUX_CORR"]
    noise = nebular_settings(provenance)["noise"]
    return np.where(masks["BALMER"], flux, np.maximum(noise, flux))


@dataclass
class FreshProduct:
    images: dict
    masks: dict
    grid: fits.Header
    provenance: dict
    metadata: dict
    aliases: dict = field(default_factory=dict)
    schema: str | None = None

    def image_name(self, name):
        """Resolve old and new names to the stored or reconstructed field."""
        key = name.upper()
        return self.aliases.get(key, key)

    def bpt_ratios(self):
        """Detected log ratios and symmetric errors in dex, keyed by nii, sii and oiii."""
        if "NII_BPT" not in self.images:
            raise ValueError("BPT ratios require a gas product")
        rv = nebular_settings(self.provenance)["rv"] if self.schema in GAS_BPT_COVARIANCE_VERSIONS else None
        pairs, errors, zero, detected = _bpt_inputs(self.images, self.masks, self.schema, rv, self.metadata)
        if detected is None:
            detected = {k: self.masks[k + "_DETECTED"] for k in BPT_LINES}
        axes = measured_bpt_ratios(pairs, detected, ratio_errors=errors, floor_errors=zero)
        return dict(zip(bpt_errors.AXES, axes, strict=True))

    def _ha_sfr_input(self):
        return _ha_sfr_input(self.images, self.masks, self.provenance)

    def _selection(self, region):
        key = self.image_name(region)
        if key in self.masks:
            return self.masks[key]
        # Older files store some of these regions. Rebuild only missing filters.
        if key == "SFR_UPPER":
            return sfr_upper(self.images["SFR_HA"], self.masks["HII"])
        if key == "UPPER":
            return self.masks["HA6562_BAD"] | (self.masks["HA6562_GOOD"] & self.masks["HB4861_BAD"])
        if key == "SUBSTITUTED":
            return ~self.masks["BALMER"] & np.isfinite(self._ha_sfr_input())
        if key == "NONSF":
            return self.masks["BALMER"] & ~self._selection("UNCLASSIFIED1") & ~self.masks["HII+COMP"]
        if key == "UNCLASSIFIED1":
            domain = scheme1_domain(self.masks["BPT_CASES"], self.images["NII_BPT_CENTRE"],
                                    self.images["NII_BPT_STABLE"], self.masks["NII_BPT_PAIR"],
                                    self.images["SII_BPT_CENTRE"], self.images["SII_BPT_STABLE"])
            return self.masks["BALMER"] & ~domain
        if key in ("NONHII", "UNCLASSIFIED2"):
            domain = scheme2_domain(self.images["NII_BPT_CENTRE"], self.images["NII_BPT_STABLE"],
                                    self.masks["NII_BPT_PAIR"], self.images["SII_BPT_STABLE"])
            if key == "UNCLASSIFIED2":
                return self.masks["BALMER"] & ~domain
            return domain & ~self.masks["HII"]
        raise KeyError(key)

    def view(self, name, region=None, *, legacy=True):
        """Apply optional region and legacy input cuts to the current recipe."""
        key = self.image_name(name)
        if key == ew_counts.FIELD and region is None:
            return self.images[key]
        selection = self._selection(region) if region else True
        base = key.removesuffix("_ERR")
        method = FIELD_METHOD.get(base, base)
        gate = {"NE_SII": "SII_DENSITY_VALID", "TE_NII": "NII_TE_VALID",
                "TE_SIII_BR24": "SIII_TE_VALID"}.get(method, method + "_VALID")
        if legacy and key != "NE_SII_ALL" and gate in self.masks:
            selection = selection & self.masks[gate]
        if key in self.masks or key in ("UPPER", "SUBSTITUTED", "SFR_UPPER"):
            return selection & self._selection(key)
        if key in line_flags.FLAGS and key not in self.images:
            line = key.removesuffix("_FLAG")
            data = line_flags.detection_flag(self.masks[line + "_DETECTED"], self.masks[line + "_UNUSABLE"])
        else:
            data = self._ha_sfr_input() if key == "HA_SFR_INPUT" else self.images[key]
        if _signed_quality(key, data):
            return np.where(selection, data, data.dtype.type(NOT_EVALUATED))
        return np.where(selection, data, np.nan)


def _spec(layout, key, values):
    return field_spec(layout, key, mask=values.dtype == bool)


def write_product(path, family, images, metadata, grid, layout, record):
    """Place selection and quality images before all measurements. Verify each stored value."""
    checks = {}
    if family == "stellar":
        images = stellar.measurements(images, metadata, layout)
    elif family == "ew":
        images = dict(images)
        # Recover this input from the matched nGIST maps, including where EW is undefined.
        images.pop("OBS_HA6562_FLUX", None)
        count = checks[ew_counts.FIELD] = images.pop(ew_counts.FIELD)
        payload = ew_counts.encode(count, images["CONT_HA_MEAN"], metadata)
        metadata = {**metadata, ew_counts.KEY: payload}
    elif family == "nebular":
        # The internal selections have served the calculations and aperture fits.
        # Rename only at the FITS boundary, before collecting Boolean images.
        names = [name for name in images if name in ("SF", "HII+COMP")]
        if len(names) != 1 or images[names[0]].dtype != bool:
            raise ValueError("Expected one Boolean scheme 1 mask (SF or HII+COMP)")
        stored = _stored_model_masks(images, metadata)
        for name in MODEL_STATUS_SOURCES:
            if name not in images or images[name].dtype != bool:
                raise ValueError(f"Expected Boolean input mask {name}")
            checks[name] = images[name]
        for name, recovered in reconstruct_model_masks(images).items():
            if not np.array_equal(recovered, checks[name]):
                raise ValueError(f"Model status does not reproduce {name}")
        if pyqz_flags.QUALITY.intersection(images):
            reported, runs = pyqz_flags.report(images)
            checks.update({k: images[k] for k in pyqz_flags.QUALITY})
            metadata = {**metadata, pyqz_flags.RUNS: runs}
            images = {**images, **reported}
            del images[pyqz_flags.OLD_OFFGRID]
        elif pyqz_flags.RUNS in metadata:
            # A partial comparison may reuse metadata from a complete gas file.
            metadata = {k: v for k, v in metadata.items() if k != pyqz_flags.RUNS}
        if set(nb_flags.QUALITY).intersection(images):
            reported, runs = nb_flags.report(images)
            checks.update({k: images[k] for k in nb_flags.QUALITY})
            metadata = {**metadata, nb_flags.RUNS: runs}
            images = {**images, **reported}
            for key in nb_flags.PARAMS:
                for suffix in nb_flags.RAW_SUFFIXES[1:]:
                    del images[key + suffix]
        elif nb_flags.RUNS in metadata:
            metadata = {k: v for k, v in metadata.items() if k != nb_flags.RUNS}
        if images.keys() & (*jy22_flags.QUALITY, *jy22_flags.ALL_FIELDS):
            reported, runs = jy22_flags.report(images)
            checks.update({k: images[k] for k in jy22_flags.QUALITY})
            metadata = {**metadata, jy22_flags.RUNS: runs}
            images = {**images, **reported}
            for key in jy22_flags.INTERNAL:
                del images[key]
        elif jy22_flags.RUNS in metadata:
            metadata = {k: v for k, v in metadata.items() if k != jy22_flags.RUNS}
        checks.update({k: images[k] for k in (*BPT_CODES, *BPT_MASKS) if k in images})
        density_checks = DENSITY_LIMIT_MASKS | density_flags.CHECKS
        if images.keys() & (density_checks | {"NE_SII", density_flags.FIELD, density_flags.OLD_FIELD}):
            metadata = {**metadata, density_flags.KEY: density_flags.encode(images)}
            checks[density_flags.FIELD] = images[density_flags.FIELD]
            for name in density_checks:
                if name not in images or images[name].dtype != bool:
                    raise ValueError(f"Expected Boolean density mask {name}")
                checks[name] = images[name]
        elif density_flags.KEY in metadata:
            metadata = {k: v for k, v in metadata.items() if k != density_flags.KEY}
        nitrogen = (temperature_flags.CHECKS | set(temperature_flags.FIELDS)
                    | temperature_flags.K25_CHECKS | set(temperature_flags.K25_FIELDS)) - {"COMMON_TE"}
        if nitrogen.intersection(images):
            reported, history = temperature_flags.report(images, joint=True, k25=True)
            checks.update({k: images[k] for k in temperature_flags.CHECKS | temperature_flags.K25_CHECKS})
            metadata = {**metadata, temperature_flags.KEY: history}
            images = {**images, **reported}
        else:
            if "COMMON_TE" in images:
                checks["COMMON_TE"] = images["COMMON_TE"]
            if temperature_flags.KEY in metadata:
                metadata = {k: v for k, v in metadata.items() if k != temperature_flags.KEY}
        if oxygen_flags.CHECKS.intersection(images) or oxygen_flags.SPECS.keys() & images.keys():
            history = oxygen_flags.encode(images)
            checks.update({k: images[k] for k in oxygen_flags.CHECKS.intersection(images)})
            metadata = {**metadata, oxygen_flags.KEY: history}
        elif oxygen_flags.KEY in metadata:
            metadata = {k: v for k, v in metadata.items() if k != oxygen_flags.KEY}
        if "L_HA" in images:
            checks["L_HA"] = images["L_HA"]
        checks.update({k: images[k] for k in C20_INTERNAL | C20_INDIVIDUAL_QUALITY if k in images})
        if "models" in metadata or any(k in images for k in strong_lines.ABUNDANCE_KEYS):
            checks.update({k: images[k] for k in strong_lines.QUALITY_KEYS})
            # Each validity mask includes the method and final abundance cuts.
            # Do not alter the caller's unmasked intermediate arrays.
            images = images.copy()
            for key in strong_lines.ABUNDANCE_KEYS:
                images[key] = np.where(checks[key + "_VALID"], images[key], np.nan)
        flags, exceptions = line_flags.encode(images, metadata["coverage"]["lines"], gas=record["settings"][family])
        checks.update({k: images[k] for k in line_flags.MASKS if k in images})
        if exceptions or line_flags.EXCEPTIONS in metadata:
            metadata = dict(metadata)
            metadata.pop(line_flags.EXCEPTIONS, None)
            if exceptions:
                metadata[line_flags.EXCEPTIONS] = exceptions
        images = {GAS_ALIASES.get(k, k): v for k, v in images.items()
                  if k not in GAS_INTERNAL_FIELDS or k in stored}
        images.update(flags)
        images["SFR_UPPER"] = sfr_upper(images["SFR_HA"], images["HII"])
    quality = [key for key in layout.quality if key in images]
    if family == "nebular":
        # Only partial, single-model comparisons can need these two masks.
        quality.extend(k for k in MODEL_STATUS_SOURCES if k in stored)
    order = quality + [k for k in layout.measurements if k in images]
    if family == "ew" and (quality or tuple(order) != EW_MEASUREMENTS):
        raise ValueError("Unexpected EW image inventory")
    if len(order) != len(images) or set(order) != set(images):
        raise ValueError(f"Unsupported or duplicate {family} fields {set(images) - set(order)}")
    masks = [k for k in quality if images[k].dtype == bool]
    sky = celestial(grid)
    info = dict(path=path.name, metadata=metadata, order=order, quality=quality, masks=masks,
                grid=dict(shape=list(images[order[0]].shape), celestial=dict(sky)))
    if family == "stellar":
        info.update(schema=layout.version, provsha=fingerprint(record))
        head = stellar.primary(record, metadata, layout.version)
    elif family == "nebular":
        info.update(schema=GAS_SCHEMA, provsha=fingerprint(record))
        info["metadata"] = {**metadata, "ngist_version": NGIST_VERSION, "balmer_floor_seed": FLOOR_SEED}
        head = gas_primary.identity(record, info["metadata"], info["schema"])
        head.extend(gas_primary.sfr_calibration(record, info["metadata"]))
        head.extend(gas_primary.detections(record))
        has_errors = "O_H_D16_ERR" in images
        if has_errors:
            info["metadata"]["strong_line_seed"] = strong_line_errors.SEED
        head.extend(gas_primary.strong_line_calibration(info["metadata"], has_errors=has_errors))
        head.extend(gas_primary.photoionisation(record, info["metadata"]))
        head.extend(gas_primary.density(metadata["plasma"], has_density="NE_SII" in images))
        head.extend(gas_primary.temperature_calibration(metadata["plasma"], order))
    elif family == "ew":
        info.update(schema=EW_SCHEMA, provsha=fingerprint(record))
        info["metadata"] = {**metadata, "ngist_version": NGIST_VERSION}
        head = ew_primary.primary(record, info["metadata"], EW_SCHEMA)
    else:
        raise ValueError(f"Unknown native product family {family}")
    if family == "nebular":
        head.add_comment("BALMER requires both H-alpha and H-beta to pass CUT_SN and CUT_FLUX.")
        head.add_comment("BALMER=0 inside the footprint assumes EBVND with a NaN error.")
        head.add_comment("BALMER=1 permits measured E(B-V)=0 with a propagated error.")
        head.add_comment("SFR uses corrected H-alpha if BALMER=1, else max(raw H-alpha, CUT_FLUX).")
        head.add_comment("See SFR_UPPER for upper-limit treatment of finite SFR outside HII.")
        head.add_comment("Apply SLZMIN and SLZMAX after each strong-line calibration.")
        head.add_comment("C20 requires CUT_SN and CUT_FLUX on each direct input line.")
        head.add_comment("O_H_COMBINED_C20 is joint. Suffix WEIGHTED denotes the mean.")
        if jy22_flags.RUNS in metadata:
            head.add_comment("JY22 statuses in manifest. MODEL_RAW_INPUT_OK = JY22_VALID != -99.")
        if pyqz_flags.OFFGRID in images:
            head.add_comment("pyqz pairs are NaN for missing codes, failed or incomplete KDE fits.")
            head.add_comment("pyqz digits 8 or 9 reject all pairs. Ignore 1 and 3 for one grid.")
            head.add_comment("Digit 2 rejects log q and log U. Digit 4 rejects abundance.")
            head.add_comment("Original pyqz status and corrected input support are in the manifest.")
        if nb_flags.RUNS in metadata:
            head.add_comment("NB errors integrate the piecewise-linear density on the grid.")
            head.add_comment("NebulaBayes uses independent checks for O/H, log U and log(P/k).")
            head.add_comment("Original NebulaBayes statuses and input support are in the manifest.")
        if "NE_SII" in images:
            head.add_comment("SII refinement threshold in manifest at plasma.exact_threshold_cm3.")
            head.add_comment("SII errors: analytic at positive E(B-V), BDNMC draws at measured")
            head.add_comment("zero, raw fit errors alone for Balmer non-detections.")
            head.add_comment("Positive R <= NERMIN gives NEMAX. Missing ratio error gives NaN.")
            head.add_comment("For corrected SII6716/SII6730, NER20 <= R < NERLOW marks FLOOR.")
            head.add_comment("Other NE_SII = NEFLOOR values mark FIXED20. Propagate errors.")
        if "OXYNMC" in head:
            head.add_comment("Seeds in manifest under plasma.nitrogen_mc and plasma.oxygen_mc.")
        elif "TN2NMC" in head:
            head.add_comment("Temperature seed in manifest under plasma.nitrogen_mc.")
        if "models" in metadata:
            head.add_comment("pyqz and NebulaBayes use corrected spectra. JY22 uses raw spectra.")
            head.add_comment("HII and HII+COMP use HII and SF aperture keys in the manifest.")
    hdus = [fits.PrimaryHDU(header=head)]
    for key in order:
        data = images[key]
        unit, scale, physical, dtype = _spec(layout, key, data)
        if data.dtype != bool and data.dtype.name != dtype:
            raise ValueError(f"Wrong precision for {key}: {data.dtype} instead of {dtype}")
        hdu = fits.ImageHDU(data.astype(dtype, copy=False), header=sky, name=key)
        hdu.header.update(BUNIT=unit, PHYSUNIT=physical, SCALE=scale,
                          SECTION="quality" if key in quality else "measurement")
        if key in masks:
            hdu.header["MASKTRUE"] = (1, "Satisfies the named selection")
        if key == "EW_HA":
            hdu.header.add_comment("Rest-frame H-alpha EW from observed flux / CONT_HA_MEAN.")
            hdu.header.add_comment("Positive for emission. No dust correction or SFR floor.")
        if key == "EW_HA_ERR":
            hdu.header["EWERR"] = (EW_ERROR_METHOD, "1-sigma from observed H-alpha flux only")
            hdu.header.add_comment("Fixed continuum. Excludes continuum error and fit covariance.")
            hdu.header.add_comment("One error per bin. NaN if EW or the line error is unavailable.")
        if key in line_flags.FLAGS:
            hdu.header.update(CUT_SN=head["CUT_SN"], FLAGMODE=head["FLAGMODE"])
        if key == "BALMER":
            for card in ("CUT_SN", "CUT_FLUX"):
                hdu.header[card] = (head[card], head.comments[card])
        if key == "GAS_E_BV":
            hdu.header.add_comment(f"BALMER=1 uses H-alpha/H-beta floored at HAHB_INT = {head['HAHB_INT']:g}.")
            hdu.header.add_comment("If BALMER fails inside the footprint, use EBVND from the primary.")
            hdu.header.add_comment("In that case line fluxes and their errors stay raw.")
        if key == "GAS_E_BV_ERR":
            hdu.header.add_comment("Propagated H-alpha and H-beta errors. NaN for assumed reddening.")
        if key in ("HA6562_FLUX_ERR_CORR", "HB4861_FLUX_ERR_CORR"):
            hdu.header.add_comment("For E(B-V)>0, both Balmer lines share a fractional error.")
            hdu.header.add_comment("Propagated jointly from independent raw H-alpha and H-beta errors.")
            hdu.header.add_comment("BALMER=1 at E(B-V)=0: max(F-P16,P84-F) about the measured flux F.")
            hdu.header.add_comment("Apply the floor per draw. See BDNMC and the seed in the manifest.")
        if key in PLASMA_COMMENTS:
            hdu.header.add_comment(PLASMA_COMMENTS[key])
        if family == "nebular":
            for card in gas_primary.temperature_extension_cards(key):
                hdu.header[card] = (head[card], head.comments[card])
        if key in oxygen_flags.SPECS:
            hdu.header.add_comment("Brazzini et al. (2024), Table 4. SIGMAnGO infers S III from N II.")
            if key.endswith("_ERR"):
                hdu.header.add_comment("Joint flux draws with tied lines. Excludes calibration scatter.")
                if key == O_TOTAL + "_ERR":
                    hdu.header.add_comment("Sum both ions and take 12+log10 in each common draw.")
        if key in BR24_FROM_NII:
            hdu.header.add_comment("Inclusive limits on measured TE_NII alone. No oxygen flux cut.")
            hdu.header.add_comment("SIGMAnGO uses the fitted line inside Fig. 3 (6000-13000 K axes).")
            hdu.header.add_comment("Te(S III) = 1.22 TE_NII - 2000. Te(O III) = 0.80 Te(S III) + 2000.")
        if key in temperature_flags.FIELDS:
            hdu.header.add_comment("Require Ha, Hb, both SII, NII5754 and the NII6548+6583 sum.")
            hdu.header.add_comment("TN2MIN and TN2MAX apply only to the measured temperature.")
            if key == "TE_NII_ERR":
                hdu.header.add_comment("Joint raw draws. Tied NII6548/6583, shared dust and SII density.")
                hdu.header.add_comment("Fixed detections. Omit undefined draws. No Te clipping.")
        if family == "nebular" and key in SFR_MAPS:
            hdu.header.add_comment("SFR_UPPER=1 marks finite SFR outside HII for upper-limit use.")
        if family == "nebular" and key in SFR_ERROR_SPECS:
            hdu.header.add_comment("Measurement error at fixed distance, conversion and geometry.")
            hdu.header.add_comment("Requires BALMER=1, HA6562_FLAG=1 and HB4861_FLAG=1. Otherwise NaN.")
            hdu.header.add_comment("SFR_UPPER=1: error on the H-alpha proxy, no confidence level.")
            if key == "LOG_SIGMA_SFR_ERR":
                hdu.header.add_comment("E(B-V)>0: fractional H-alpha error divided by ln(10).")
                hdu.header.add_comment("E(B-V)=0: max(log density-P16,P84-log density) in dex.")
                hdu.header.add_comment("Use paired Balmer draws. See BDNMC and the seed in the manifest.")
            else:
                hdu.header.add_comment("Same fractional uncertainty as the corrected H-alpha flux.")
        _describe_quality(hdu.header, key)
        if _signed_quality(key, data):
            hdu.header["MISSCODE"] = (NOT_EVALUATED, "No value. Keep distinct from zero.")
        if family == "nebular":
            for card in gas_primary.model_extension_cards(key):
                hdu.header[card] = (head[card], head.comments[card])
        if key in pyqz_flags.REPORTED:
            for card in ("QZOFFLIM", "QZOFFAPP"):
                hdu.header[card] = (head[card], head.comments[card])
            if key == pyqz_flags.OFFGRID:
                hdu.header.add_comment("Percent of draws outside the grid. NaN when unavailable.")
                hdu.header.add_comment("Optionally require a finite measurement and PYQZ_OFFGRID < 32%.")
            else:
                digit = 4 if key.startswith("O_H") else 2
                hdu.header.add_comment(f"NaN for incomplete fits or pyqz digits {digit}, 8 or 9. See primary.")
                if key == "LOG_U_PYQZ":
                    hdu.header.add_comment("Derived from LOG_Q_PYQZ by subtracting LOGC_CGS.")
                elif key == "LOG_U_PYQZ_ERR":
                    hdu.header.add_comment("Identical to LOG_Q_PYQZ_ERR in dex.")
        if key in jy22_flags.FIELDS:
            for card in ("JY22CUT", "JY22APP", "JY22EDGE", *jy22_flags.SUMMARY_CARDS):
                hdu.header[card] = (head[card], head.comments[card])
            if key.endswith("_ERR"):
                hdu.header.add_comment("Marginal posterior standard deviation about the mean in dex.")
            if key == jy22_flags.LOG_Q:
                hdu.header.add_comment("Derived from LOG_U_JY22 by adding LOGC_CGS.")
            elif key == jy22_flags.LOG_Q + "_ERR":
                hdu.header.add_comment("Identical to LOG_U_JY22_ERR in dex.")
            if key in jy22_flags.EDGES:
                hdu.header.add_comment("NaN for failed or skipped fits and this parameter's grid edge.")
            else:
                hdu.header.add_comment("Retained for all finite fits, including edge and poor fits.")
            if key == "JY22_CHI2_MIN":
                hdu.header.add_comment("Optional fit check. Require a finite parameter separately.")
        if family == "nebular" and key in STRONG_ABUNDANCES:
            for card in ("SLZMIN", "SLZMAX"):
                hdu.header[card] = (head[card], head.comments[card])
        if key in strong_lines.ABUNDANCE_KEYS:
            hdu.header.add_comment("NaN for missing or rejected abundance. No region cut applied.")
            hdu.header.add_comment("Require FLAG=1 for " + ", ".join(strong_lines.DIRECT_LINES[key]) + ".")
        if key in STRONG_ERROR_SPECS:
            hdu.header.add_comment("Measurement error only. Excludes calibration scatter.")
            hdu.header.add_comment("max(Z-P16,P84-Z) in dex about measured Z. See SLNMC and manifest seed.")
            hdu.header.add_comment("Apply selection and calibration limits to measurements only.")
            hdu.header.add_comment("BALMER=1 uses shared reddening draws. BALMER=0 fixes E(B-V)=0.")
            hdu.header.add_comment("NaN if Z was rejected or no finite draw remains.")
            if key == "O_H_PG16_SCAL_ERR":
                hdu.header.add_comment("Reselect the PG16 S branch in each draw.")
        if key == "O_H_D16":
            hdu.header["D16MIN"] = (strong_lines.D16_RANGE[0], "Inclusive lower bound in 12+log(O/H)")
            hdu.header["D16MAX"] = (strong_lines.D16_RANGE[1], "Inclusive upper bound in 12+log(O/H)")
        if key == "O_H_PG16_SCAL":
            hdu.header["PG16MIN"] = (strong_lines.PG16_SCAL_RANGE[0], "Inclusive lower bound in 12+log(O/H)")
            hdu.header["PG16MAX"] = (strong_lines.PG16_SCAL_RANGE[1], "Inclusive upper bound in 12+log(O/H)")
            hdu.header.add_comment("Pilyugin & Grebel (2016) S calibration. Adopted Te sample limits.")
        if key == "O_H_N2S2_N06":
            hdu.header["N06MIN"] = (strong_lines.N06_RANGE[0], "Exclusive lower bound in 12+log(O/H)")
            hdu.header["N06MAX"] = (strong_lines.N06_RANGE[1], "Exclusive upper bound in 12+log(O/H)")
            hdu.header.add_comment("Nagao et al. (2006). Positive corrected NII6583, SII6716, SII6730.")
        if key in INDEX_LIMITS:
            index, calibration = key.removeprefix("O_H_").split("_")
            low, high = INDEX_LIMITS[key]
            hdu.header[calibration + "MIN"] = (low, f"Exclusive lower bound on the {index} index")
            hdu.header[calibration + "MAX"] = (high, f"Exclusive upper bound on the {index} index")
            if key == "O_H_N2_M13":
                hdu.header.add_comment("N2 sensitivity decreases near -0.4 (Marino et al. 2013).")
            if key == "O_H_N2_PP04":
                hdu.header.add_comment("Pettini & Pagel (2004), equation 2, cubic N2 calibration.")
            if key == "O_H_O3N2_PP04":
                hdu.header.add_comment("Pettini & Pagel (2004), equation 3, linear O3N2 calibration.")
        if key in nb_flags.FIELDS:
            for card in ("NBCHILIM", "NBCHIAPP", "NBESTIM", "NBERRTYP", "NBERRP"):
                hdu.header[card] = (head[card], head.comments[card])
            if key == "NB_CHI2_RED":
                hdu.header.add_comment("At marginal modes, excluding grid error. Optional cut <= 10.")
            else:
                hdu.header.add_comment("NaN for missing estimates, own mode near edge or open interval.")
                if key in nb_flags.REPORTED:
                    hdu.header.add_comment("Sampled marginal posterior mode.")
                else:
                    hdu.header.add_comment("Symmetric radius enclosing 68% of the marginal about the mode.")
                if key == nb_flags.LOG_Q:
                    hdu.header.add_comment("Derived from LOG_U_NEBULABAYES by adding LOGC_CGS.")
                elif key == nb_flags.LOG_Q + "_ERR":
                    hdu.header.add_comment("Identical to LOG_U_NEBULABAYES_ERR in dex.")
        if family == "stellar" and key.endswith("_ERR"):
            hdu.header.add_comment("Formal uncertainty. See the primary header for included terms.")
        if key in ("NII_BPT", "SII_BPT"):
            hdu.header.add_comment("-1 unknown or non-detection, 0 unclassified, 1-3 stable class")
            hdu.header.add_comment("All required line flags must be 1. BALMER=0 uses raw fluxes.")
            hdu.header.add_comment("Corrected centre and four axis offsets at +/-1 sigma must agree.")
            hdu.header.add_comment("E(B-V)>0: propagate raw errors through the shared decrement.")
            hdu.header.add_comment("Detected E(B-V)=0: see bpt_floor_errors_dex in the gas manifest.")
            hdu.header.add_comment("1 H II, " + ("2 composite, 3 AGN" if key == "NII_BPT" else "2 LINER, 3 Seyfert"))
        if key in C20_SPECS:
            hdu.header["C20RECP"] = head["C20RECP"]
        if key == "COMBINED_C20_NMETHOD":
            hdu.header.add_comment("Final joint ratios. 0 missing, 1 individual, 2-4 joint fit.")
        elif key == "COMBINED_C20_WEIGHTED_NMETHOD":
            hdu.header.add_comment("0-6 C20 estimates with finite abundance and positive finite error.")
        elif key.startswith("C20_") and key.endswith("_NROOT"):
            hdu.header.add_comment("Allowed roots. -1 no usable ratio, 0 no solution in range")
        elif key == "COMBINED_C20_WEIGHTED_SCATTER":
            hdu.header.add_comment("Weighted RMS in dex. Zero for one contributor, NaN for none.")
        elif key.endswith("_C20_VALID"):
            hdu.header.add_comment("Accepted solution before HII or HII+COMP selection")
        elif key == "O_H_COMBINED_C20":
            hdu.header.add_comment("Median joint chi-square refit, or the only remaining diagnostic.")
        elif key == "O_H_COMBINED_C20_ERR":
            hdu.header.add_comment("max(P50-P16,P84-P50) with calibration residuals for joint fits.")
            hdu.header.add_comment("One diagnostic copies its individual value and uncertainty.")
        elif key == "O_H_COMBINED_C20_WEIGHTED":
            hdu.header.add_comment("Inverse-variance mean of the six accepted individual estimates.")
        elif key == "O_H_COMBINED_C20_WEIGHTED_ERR":
            hdu.header.add_comment("sqrt(1/sum(w) + COMBINED_C20_WEIGHTED_SCATTER^2), w = 1/sigma^2.")
            hdu.header.add_comment("Covariance between methods is omitted.")
        elif key in C20_PAIRS and key.endswith("_ERR"):
            hdu.header.add_comment("Larger branch excursion plus abundance scatter in quadrature.")
        if key in ("O_H_O3S2_C20", "O_H_COMBINED_C20", "O_H_COMBINED_C20_WEIGHTED"):
            hdu.header["O3S2DEN"] = head["O3S2DEN"]
        hdus.append(hdu)
    fits.HDUList(hdus).writeto(path, checksum=True, output_verify="exception")
    info["sha256"] = digest(path)
    info["metasha"] = fingerprint(info)
    reopened = _read(path, family, info, record, layout if family == "stellar" else None)
    check_grid(reopened.grid, grid)
    for name, original in checks.items():
        if not np.array_equal(original, reopened.images[name], equal_nan=True):
            raise ValueError(f"Changed reconstructed field {name}")
    for key, original in images.items():
        saved = reopened.images[key]
        if (not np.array_equal(original, saved, equal_nan=True)
                or (original.dtype.kind == "f" and
                    np.any((original == 0) & (np.signbit(original) != np.signbit(saved))))):
            raise ValueError(f"Changed image {key}")
    return info


def _check_sfr_errors(images, detections):
    """Verify the shared support and scaling without resampling the Balmer fits."""
    ha = images["HA6562_FLUX_CORR"], images["HA6562_FLUX_ERR_CORR"]
    fraction = sfr_fractional_error(images["SFR_HA"], ha, detections)
    for name in ("SFR_HA", "SIGMA_SFR"):
        if not np.array_equal(images[name + "_ERR"], images[name] * fraction, equal_nan=True):
            raise ValueError(f"Inconsistent measurement error for {name}")
    log_error = images["LOG_SIGMA_SFR_ERR"]
    use = np.isfinite(fraction)
    positive = use & (images["GAS_E_BV"] > 0.)
    if (not np.isnan(log_error[~use]).all() or not np.isfinite(log_error[use]).all()
            or np.any(log_error[use] < 0.)
            or not np.allclose(log_error[positive], fraction[positive] / np.log(10.), rtol=1.e-14, atol=0.)):
        raise ValueError("Inconsistent measurement error for LOG_SIGMA_SFR")


def _check_abundance_order(info, start):
    """Full products have both groups. Single-model comparisons can omit them."""
    order = info["order"]
    complete = "models" in info["metadata"]
    for pairs, label in ((STRONG_PAIRS, "seven adjacent strong-line"),
                         (C20_PAIRS, "six adjacent individual C20")):
        if not complete and not any(k in order for k in pairs):
            continue
        if tuple(order[start:start + len(pairs)]) != pairs:
            raise ValueError(f"Expected {label} abundance and error pairs")
        start += len(pairs)
    if info["schema"] in GAS_JOINT_VERSIONS and (complete or any("C20" in k for k in order)):
        counts = c20_maps.COUNTS
        fields = c20_maps.MEASUREMENTS
        if (not set(C20_PAIRS).issubset(order) or "COMBINED_C20_SCATTER" in order
                or tuple(order[start:start + len(fields)]) != fields
                or counts[0] not in info["quality"] or set(counts).intersection(info["masks"])):
            raise ValueError("Expected seven combined C20 fields")
        pos = info["quality"].index(counts[0])
        if tuple(info["quality"][pos:pos + len(counts)]) != counts:
            raise ValueError("Expected adjacent joint and weighted C20 counts")


def _gas_aliases(info):
    """Validate the versioned mask inventory before enabling lookup aliases."""
    stored = set()
    if "schema" not in info:
        name, excluded = "SF", {"HII+COMP"}
    elif info["schema"] == "0.2":
        name, excluded = "SF", GAS_FOOTPRINT_MASKS | {"HII+COMP"}
    elif info["schema"] == "0.3":
        name, excluded = "HII+COMP", GAS_INTERNAL_03 | {"SF"}
    elif info["schema"] == "0.4":
        name, excluded = "HII+COMP", GAS_INTERNAL_04 | {"SF"}
    elif info["schema"] == "0.5":
        name, excluded = "HII+COMP", GAS_INTERNAL_05 | {"SF", "HA_SFR_INPUT"}
    elif info["schema"] in GAS_MODEL_VERSIONS:
        reported = info["schema"] in GAS_PYQZ_REPORT_VERSIONS
        stored = _stored_model_masks(info["order"], info["metadata"], version=info["schema"])
        if reported or info["schema"] == "0.29":
            pyqz_flags.check_inventory(info, manifest=reported)
        if info["schema"] in GAS_NB_REPORT_VERSIONS:
            nb_flags.check_inventory(info)
        if info["schema"] in GAS_JY22_REPORT_VERSIONS:
            jy22_flags.check_inventory(info)
        internal = {"0.6": GAS_INTERNAL_06 | {"HA_SFR_INPUT"}, "0.7": GAS_INTERNAL_07,
                    "0.8": GAS_INTERNAL_08, "0.9": GAS_INTERNAL_09,
                    "0.10": GAS_INTERNAL_010,
                    **dict.fromkeys(GAS_STRONG_VERSIONS, GAS_INTERNAL_011),
                    **dict.fromkeys(GAS_SFR_MAP_VERSIONS, GAS_INTERNAL_024),
                    "0.29": GAS_INTERNAL_029,
                    "0.30": GAS_INTERNAL_030,
                    **dict.fromkeys(GAS_NB_REPORT_VERSIONS, GAS_INTERNAL_031),
                    "0.33": GAS_INTERNAL_033,
                    **dict.fromkeys(GAS_JY22_REPORT_VERSIONS, GAS_INTERNAL_036),
                    "0.37": GAS_INTERNAL_037,
                    **dict.fromkeys(GAS_DENSITY_LIMIT_VERSIONS, GAS_INTERNAL_038),
                    "0.43": GAS_INTERNAL_043,
                    "0.44": GAS_INTERNAL_044,
                    **dict.fromkeys(GAS_NII_TEMPERATURE_VERSIONS, GAS_INTERNAL_045),
                    **dict.fromkeys(GAS_K25_VERSIONS, GAS_INTERNAL_047),
                    **dict.fromkeys(GAS_OXYGEN_VERSIONS, GAS_INTERNAL_FIELDS)}[info["schema"]]
        name, excluded = "HII+COMP", (internal - stored) | {"SF"}
    else:
        raise ValueError("Unexpected gas schema")
    if (info.get("schema") not in GAS_SFR_ERROR_VERSIONS
            and SFR_ERROR_SPECS.keys() & set(info["order"])):
        raise ValueError("Unexpected SFR errors in an earlier gas schema")
    if (info.get("schema") not in GAS_STRONG_ERROR_VERSIONS
            and STRONG_ERROR_SPECS.keys() & set(info["order"])):
        raise ValueError("Unexpected strong-line errors in an earlier gas schema")
    if (info.get("schema") not in GAS_JOINT_VERSIONS
            and any("COMBINED_C20_WEIGHTED" in k for k in info["order"])):
        raise ValueError("Unexpected weighted C20 fields in an earlier gas schema")
    if info.get("schema") in GAS_LINE_VERSIONS:
        lines = info["metadata"]["coverage"]["lines"]
        expected = {line + "_FLAG" for line in lines}
        if (len(expected) != len(lines) or not expected <= line_flags.FLAGS
                or any(line_flags.FLAGS.intersection(info[k]) != expected for k in ("order", "quality"))
                or line_flags.FLAGS.intersection(info["masks"])):
            raise ValueError("Unexpected gas line flag inventory")
    for field in ("order", "quality", "masks"):
        names = [imported_gas_name(k) for k in info[field]]
        if (len(set(names)) != len(names) or (info.get("schema") in GAS_PG16_VERSIONS and names != info[field])
                or names.count(name) != 1 or excluded.intersection(names)
                or any(info[field].count(key) != 1 for key in stored)):
            raise ValueError(f"Unexpected gas mask inventory in {field}")
        if info[field].count("SFR_UPPER") != int(info.get("schema") in GAS_SFR_VERSIONS):
            raise ValueError(f"Unexpected SFR_UPPER inventory in {field}")
    if info.get("schema") in GAS_DENSITY_PAIR_VERSIONS:
        density = ["NE_SII", "NE_SII_ERR"]
        order = info["order"]
        if "models" in info["metadata"] or any(k in order for k in density):
            start = order.index(density[0]) if density[0] in order else len(order)
            if (order[start:start + 2] != density
                    or any(k in info["quality"] or k in info["masks"] for k in density)):
                raise ValueError("Expected adjacent NE_SII and NE_SII_ERR measurements")
    if info.get("schema") in GAS_DENSITY_FLAG_VERSIONS:
        present = "NE_SII" in info["order"]
        stored_flag = present and info["schema"] == "0.43"
        if (any(density_flags.OLD_FIELD in info[k] for k in ("order", "quality", "masks"))
                or any((density_flags.FIELD in info[k]) != stored_flag for k in ("order", "quality"))
                or density_flags.FIELD in info["masks"] or (density_flags.KEY in info["metadata"]) != present):
            raise ValueError("Inconsistent NE_SII_FLAG inventory or density refinement history")
    if info.get("schema") in GAS_NII_TEMPERATURE_VERSIONS:
        fields = temperature_flags.FIELDS
        order = info["order"]
        present = fields[0] in order
        if (present != (temperature_flags.KEY in info["metadata"]) or present != (fields[1] in order)
                or (present and ("NE_SII" not in order or order.index(fields[1]) != order.index(fields[0]) + 1
                                 or set(fields).intersection(info["quality"] + info["masks"])))):
            raise ValueError("Expected adjacent [N II] temperature pair and matching history")
        if info["schema"] in GAS_K25_VERSIONS:
            pair = temperature_flags.K25_FIELDS
            start = order.index(fields[1]) + 1 if present else len(order)
            if (any((key in order) != present for key in pair)
                    or (present and tuple(order[start:start + 2]) != pair)
                    or set(pair).intersection(info["quality"] + info["masks"])):
                raise ValueError("Expected adjacent K25 pair after [N II] temperature")
        if info["schema"] in GAS_BR24_FROM_NII_VERSIONS:
            start = order.index(temperature_flags.K25_FIELDS[1]) + 1 if present else len(order)
            if (set(LEGACY_NII_CHAIN).intersection(order)
                    or any((k in order) != present for k in BR24_FROM_NII)
                    or (present and tuple(order[start:start + 2]) != BR24_FROM_NII)
                    or set(BR24_FROM_NII).intersection(info["quality"] + info["masks"])):
                raise ValueError("Expected adjacent inferred [O III] pair after K25")
        if info["schema"] in GAS_OXYGEN_VERSIONS:
            oxygen_flags.validate_inventory(info)
    # Only earlier partial comparisons can omit the pair. From 0.22 both
    # reddening maps are needed to recover the BPT axis offsets.
    if info.get("schema") in GAS_REDDENING_VERSIONS:
        pair = list(GAS_REDDENING_NAMES.values())
        start = len(info["quality"])
        required = (info["schema"] in GAS_BPT_COVARIANCE_VERSIONS or "models" in info["metadata"]
                    or any(k in info["order"] for k in pair))
        if (any(k in info["order"] for k in GAS_REDDENING_NAMES)
                or (required and info["order"][start:start + 2] != pair)):
            raise ValueError("Expected GAS_E_BV and GAS_E_BV_ERR as the first gas measurements")
        if info["schema"] in GAS_PAIRED_VERSIONS:
            if required:
                start += len(pair)
            pairs = corrected_line_pairs(info["metadata"]["coverage"]["lines"])
            if info["order"][start:start + len(pairs)] != pairs:
                raise ValueError("Expected adjacent corrected flux and error pairs in coverage order")
            if info["schema"] in GAS_SFR_MAP_VERSIONS:
                start += len(pairs)
                # Partial model comparisons can retain the per-spaxel SFR alone.
                group = SFR_PAIRS if info["schema"] in GAS_SFR_ERROR_VERSIONS else SFR_MAPS
                complete = "models" in info["metadata"] or any(k in info["order"] for k in group[1:])
                if complete and tuple(info["order"][start:start + len(group)]) != group:
                    raise ValueError("Expected adjacent SFR_HA, SIGMA_SFR and LOG_SIGMA_SFR in schema order")
                if info["schema"] in GAS_STRONG_ERROR_VERSIONS:
                    _check_abundance_order(info, start + (len(group) if complete else 1))
    elif set(GAS_REDDENING_NAMES.values()).intersection(info["order"]):
        raise ValueError("Unexpected reddening name for earlier gas schema")
    aliases = GAS_ALIASES.copy() if name == "HII+COMP" else {"HII+COMP": "SF"}
    if density_flags.OLD_FIELD in info["order"]:
        aliases[density_flags.FIELD] = density_flags.OLD_FIELD
    if info.get("schema") in GAS_NB_MODE_VERSIONS and nb_flags.RUNS in info["metadata"]:
        aliases.update({k + "_MODE": k for k in nb_flags.REPORTED})
    if info.get("schema") not in GAS_PYQZ_REPORT_VERSIONS and pyqz_flags.OLD_OFFGRID in info["order"]:
        aliases[pyqz_flags.OFFGRID] = pyqz_flags.OLD_OFFGRID
    if info.get("schema") in GAS_COMBINED_VERSIONS:
        aliases["COMBINED_C20_FORMAL_ERR"] = "COMBINED_C20_IVAR_ERR"
    elif "COMBINED_C20_FORMAL_ERR" in info["order"]:
        aliases["COMBINED_C20_IVAR_ERR"] = "COMBINED_C20_FORMAL_ERR"
    return aliases


def _verify_image(hdu, layout, info):
    """Check every physical extension, including fields without recipe-specific cards."""
    name, head = hdu.name, hdu.header
    mask = name in info["masks"]
    unit, scale, physical, dtype = field_spec(layout, name, mask=mask)
    expected = dict(EXTNAME=name, BUNIT=unit, SCALE=scale, PHYSUNIT=physical,
                    SECTION="quality" if name in info["quality"] else "measurement")
    if mask:
        expected["MASKTRUE"] = 1
    if (not isinstance(hdu, fits.ImageHDU) or hdu.data.dtype.name != dtype
            or any(k in head for k in ("BLANK", "BSCALE", "BZERO"))
            or ("MASKTRUE" in head) != mask
            or any(head.get(k) != v or head.count(k) != 1 for k, v in expected.items())):
        raise ValueError(f"Unexpected native field metadata for {name}")
    if name in ("NII_BPT", "SII_BPT") and not np.isin(hdu.data, (-1, 0, 1, 2, 3)).all():
        raise ValueError(f"Invalid BPT class in {name}")


def _read(path, family, info, record, stellar_layout=None, *, schema=None):
    if digest(require_file(path)) != info["sha256"]:
        raise ValueError(f"Product digest mismatch for {path.name}")
    images, masks, aliases = {}, {}, {}
    is_nebular = family in ("nebular", "gas")
    is_ew = family in ("ew", "ewha")
    native = family == "stellar" and "schema" in info
    version = record["schema"]
    if is_nebular:
        version = info.get("schema", version)
        aliases = _gas_aliases(info)
    elif is_ew and "schema" in info:
        version = info["schema"]
        if (version not in EW_COUNT_VERSIONS or info["masks"] or info["quality"]
                or (version in EW_ORDERS and tuple(info["order"]) != EW_ORDERS[version])
                or ew_counts.FIELD in info["order"] or "CONT_HA_MEAN" not in info["order"]):
            raise ValueError("Unexpected EW schema or image inventory")
    revised_detection = is_nebular and version in GAS_DETECTION_HEADER_VERSIONS
    revised_strong = is_nebular and version in GAS_STRONG_HEADER_VERSIONS
    revised_models = is_nebular and version in GAS_MODEL_HEADER_VERSIONS
    revised_temperatures = is_nebular and version in GAS_TEMPERATURE_HEADER_VERSIONS
    flux_card = "CUT_FLUX" if revised_detection else "NOISE"
    with fits.open(path, memmap=False, do_not_scale_image_data=True) as hdus:
        head = hdus[0].header
        if native:
            mc = info["metadata"]["templates"]["mc"].get("used", 0)
            if (info["schema"] != stellar_layout.version or info["masks"] or info["quality"]
                    or info["order"] != stellar_layout.expected(mc >= 2)
                    or info.get("provsha") != fingerprint(record)
                    or info.get("metasha") != fingerprint({k: v for k, v in info.items() if k != "metasha"})):
                raise ValueError("Unexpected stellar schema, provenance or image order")
            stellar.verify_header(head, stellar.primary(record, info["metadata"], stellar_layout.version))
            aliases = stellar_layout.aliases
        elif is_ew and version in EW_PRIMARY_VERSIONS:
            if (info.get("provsha") != fingerprint(record)
                    or info.get("metasha") != fingerprint({k: v for k, v in info.items() if k != "metasha"})):
                raise ValueError("Unexpected FITS identity, provenance or image order")
            ew_primary.verify(head, record, info)
        elif is_nebular and version in GAS_PRIMARY_VERSIONS:
            if (info.get("provsha") != fingerprint(record)
                    or info.get("metasha") != fingerprint({k: v for k, v in info.items() if k != "metasha"})):
                raise ValueError("Unexpected FITS identity, provenance or image order")
            gas_primary.verify_identity(head, record, info)
            if version in GAS_GEOMETRY_VERSIONS:
                gas_primary.verify_sfr_calibration(head, record, info)
            if revised_detection:
                gas_primary.verify_detections(head, record)
            if revised_strong:
                gas_primary.verify_strong_line_calibration(head, info)
            if revised_models:
                gas_primary.verify_photoionisation(head, record, info)
            if version in GAS_DENSITY_HEADER_VERSIONS:
                gas_primary.verify_density(head, info)
            if revised_temperatures:
                calibration = gas_primary.temperature_calibration(info["metadata"]["plasma"], info["order"])
                gas_primary.verify_temperature_cards(head, calibration)
        elif (head.get("PROFILE") != PROFILE or head["MODULE"] != family
                or head["SCHEMAV"] != version
                or head["PROVSHA"] != fingerprint(record)
                or head["METASHA"] != fingerprint({k: v for k, v in info.items() if k != "sha256"})):
            raise ValueError("Unexpected FITS identity, provenance or image order")
        elif family == "stellar":
            aliases = {v: k for k, v in stellar_layout.aliases.items()}
        balmer_seed = info["metadata"].get("balmer_floor_seed") if revised_detection else head.get("BDSEED")
        if (is_nebular and version in GAS_FLOOR_MC_VERSIONS
                and (head.get("BDNMC"), balmer_seed) != (FLOOR_DRAWS, FLOOR_SEED)):
            raise ValueError("Unexpected Balmer floor sampling settings")
        if is_nebular and version in GAS_SN_VERSIONS and not revised_detection:
            config = record["settings"][family]
            if (head.get("FLAGMODE"), head.get("CUT_SN"), head.get("NOISE")) != ("SN", config["cut"], config["noise"]):
                raise ValueError("Unexpected gas detection settings")
        if (is_nebular and not revised_strong and version in GAS_STRONG_ERROR_VERSIONS
                and "O_H_D16_ERR" in info["order"]
                and (head.get("SLNMC"), head.get("SLSEED")) != (strong_line_errors.DRAWS, strong_line_errors.SEED)):
            raise ValueError("Unexpected strong-line sampling settings")
        revised = is_nebular and version in GAS_JOINT_VERSIONS
        if revised and not revised_strong and any(k in C20_SPECS for k in info["order"]):
            recipe = c20_maps.recipe()
            expected = dict(C20RECP=recipe["id"], O3S2DEN=recipe["o3s2_denominator"], C20PRIOR="NONE",
                            C20XMIN=curti20.X_RANGE[0], C20XMAX=curti20.X_RANGE[1],
                            C20NMC=c20_maps.DRAWS, C20FSEED=c20_maps.FLUX_SEED,
                            C20CSEED=c20_maps.CALIBRATION_SEED, C20FRAC=c20_maps.MIN_SECONDARY)
            if info["metadata"].get("c20") != recipe or any(head.get(k) != v for k, v in expected.items()):
                raise ValueError("Unexpected resolved C20 recipe or sampling settings")
        if ([h.name for h in hdus[1:]] != info["order"]
                or len(set(info["order"])) != len(hdus) - 1
                or info["order"][:len(info["quality"])] != info["quality"]):
            raise ValueError("Unexpected FITS identity, provenance or image order")
        layout = stellar_layout if native else None
        if is_nebular and version in GAS_TEMPERATURE_HEADER_VERSIONS and "models" in info["metadata"]:
            layout = verify_gas_order(schema or load_schema(), record["run"]["band"], info)
        elif is_ew and version in EW_PRIMARY_VERSIONS:
            layout = ew_layout(schema or load_schema(), record["run"]["band"])
        if layout is not None and (hdus[0].name != "PRIMARY" or head["NAXIS"] != 0):
            raise ValueError("Expected a header-only primary HDU")
        sky = celestial(hdus[1].header)
        # Earlier manifests have only inter-extension alignment and file digests.
        if "grid" in info:
            if info["grid"]["shape"] != list(hdus[1].shape):
                raise ValueError("Unexpected native grid size")
            check_grid(sky, fits.Header(info["grid"]["celestial"]))
        for hdu in hdus:
            if hdu.verify_checksum() != 1 or hdu.verify_datasum() != 1:
                raise ValueError(f"Checksum mismatch for {hdu.name}")
            if (is_nebular and version in GAS_FINAL_CUT_VERSIONS
                    and (hdu is hdus[0] or hdu.name in STRONG_ABUNDANCES)):
                if (hdu.header.get("SLZMIN"), hdu.header.get("SLZMAX")) != strong_lines.FINAL_RANGE:
                    raise ValueError(f"Unexpected final strong-line interval for {hdu.name}")
                # The other seven maps are checked by reconstruct_strong_lines.
                if hdu.name in STRONG_ABUNDANCES and hdu.name not in strong_lines.ABUNDANCE_KEYS:
                    if not (np.isnan(hdu.data) | strong_lines.in_range(hdu.data, *strong_lines.FINAL_RANGE)).all():
                        raise ValueError(f"Out-of-range C20 abundance in {hdu.name}")
            if hdu is hdus[0]:
                continue
            if revised_models:
                gas_primary.verify_model_extension(hdu.header, head, hdu.name)
            if revised_temperatures:
                gas_primary.verify_temperature_cards(hdu.header, head, hdu.name)
            check_grid(hdu.header, sky)
            values = hdu.data
            if is_ew and version in EW_ERROR_VERSIONS and hdu.name in ("EW_HA", "EW_HA_ERR"):
                if (values.dtype.name != "float64" or hdu.header.get("SECTION") != "measurement"
                        or hdu.header.get("BUNIT") != "Angstrom" or hdu.header.get("PHYSUNIT") != "Angstrom"
                        or hdu.header.get("SCALE") != "linear"
                        or (hdu.name == "EW_HA_ERR" and hdu.header.get("EWERR") != EW_ERROR_METHOD)):
                    raise ValueError(f"Unexpected EW field metadata for {hdu.name}")
            if revised and hdu.name in C20_SPECS:
                spec = C20_SPECS[hdu.name]
                section = "quality" if hdu.name in c20_maps.COUNTS else "measurement"
                if (values.dtype.name != spec["dtype"] or hdu.header.get("SECTION") != section
                        or hdu.header.get("BUNIT") != spec["unit"] or hdu.header.get("SCALE") != spec["scale"]
                        or hdu.header.get("PHYSUNIT") != spec["physical_unit"]
                        or hdu.header.get("C20RECP") != head["C20RECP"]):
                    raise ValueError(f"Unexpected C20 field metadata for {hdu.name}")
            if native or (is_nebular and hdu.name in GAS_ERROR_SPECS):
                spec = stellar_layout.additions[hdu.name] if native else GAS_ERROR_SPECS[hdu.name]
                if (values.dtype.name != spec["dtype"] or hdu.header.get("SECTION") != "measurement"
                        or hdu.header.get("BUNIT") != spec["unit"] or hdu.header.get("SCALE") != spec["scale"]
                        or hdu.header.get("PHYSUNIT") != spec["physical_unit"]):
                    raise ValueError(f"Unexpected {family} field metadata for {hdu.name}")
            if values.shape != hdus[1].shape or values.ndim != 2:
                raise ValueError(f"Inconsistent shape for {hdu.name}")
            if (is_nebular and version in GAS_D16_VERSIONS and hdu.name == "O_H_D16"
                    and (hdu.header.get("D16MIN"), hdu.header.get("D16MAX")) != strong_lines.D16_RANGE):
                raise ValueError("Unexpected D16 abundance interval")
            if (is_nebular and version in GAS_PG16_VERSIONS and hdu.name == "O_H_PG16_SCAL"
                    and (hdu.header.get("PG16MIN"), hdu.header.get("PG16MAX")) != strong_lines.PG16_SCAL_RANGE):
                raise ValueError("Unexpected PG16 S calibration abundance interval")
            if (is_nebular and version in GAS_N06_VERSIONS and hdu.name == "O_H_N2S2_N06"
                    and (hdu.header.get("N06MIN"), hdu.header.get("N06MAX")) != strong_lines.N06_RANGE):
                raise ValueError("Unexpected N06 abundance interval")
            if is_nebular and hdu.name in INDEX_LIMITS:
                calibration = hdu.name.rsplit("_", 1)[1]
                bounds = (hdu.header.get(calibration + "MIN"), hdu.header.get(calibration + "MAX"))
                if version in INDEX_VERSIONS[calibration] and bounds != INDEX_LIMITS[hdu.name]:
                    raise ValueError(f"Unexpected {calibration} index interval for {hdu.name}")
            if (is_nebular and version in GAS_LINE_VERSIONS and hdu.name in line_flags.FLAGS
                    and (hdu.header.get("SECTION") != "quality" or hdu.header.get("SCALE") != "code"
                         or "MASKTRUE" in hdu.header or hdu.header.get("CUT_SN") != head["CUT_SN"]
                         or (version in GAS_SN_VERSIONS and
                             (hdu.header.get("FLAGMODE") != "SN" or "NOISE" in hdu.header
                              or "CUT_FLUX" in hdu.header))
                         or (version not in GAS_SN_VERSIONS and hdu.header.get("NOISE") != head["NOISE"]))):
                raise ValueError(f"Invalid line flag metadata for {hdu.name}")
            if is_nebular and version in GAS_SN_VERSIONS and hdu.name == "BALMER":
                if ((revised_detection and "NOISE" in hdu.header)
                        or any(k not in hdu.header or hdu.header.count(k) != 1 or hdu.header[k] != head[k]
                               for k in ("CUT_SN", flux_card))):
                    raise ValueError("Invalid BALMER thresholds")
            if (is_nebular and version in GAS_MODEL_VERSIONS
                    and any(hdu.name in group for group in MODEL_STATUS_SOURCES.values())
                    and (hdu.name not in info["quality"] or hdu.header.get("MISSCODE") != NOT_EVALUATED)):
                raise ValueError(f"Invalid model status metadata for {hdu.name}")
            if (is_nebular and version in GAS_NII_TEMPERATURE_VERSIONS
                    and hdu.name in temperature_flags.FIELDS):
                if (hdu.header.get("SECTION") != "measurement" or hdu.header.get("BUNIT") != "K"
                        or values.dtype.name != "float64" or hdu.header.get("CUT_SN") != head.get("CUT_SN")
                        or any((hdr.get("TN2MIN"), hdr.get("TN2MAX")) != temperature_flags.LIMITS
                               for hdr in (head, hdu.header))):
                    raise ValueError("Invalid [N II] temperature metadata")
                if not revised_temperatures and version in GAS_NII_MC_VERSIONS:
                    expected = (nitrogen_errors.DRAWS, nitrogen_errors.SEED, "MAXEXC")
                    if (info["metadata"]["plasma"].get("nitrogen_mc") != nitrogen_errors.recipe()
                            or any((hdr.get("TN2NMC"), hdr.get("TN2SEED"), hdr.get("TN2ERR")) != expected
                                   for hdr in (head, hdu.header))):
                        raise ValueError("Invalid [N II] Monte Carlo settings")
            if is_nebular and version in GAS_K25_VERSIONS and hdu.name in temperature_flags.K25_FIELDS:
                cards = ("K25MIN", "K25MAX", "K25SLOP", "K25INT", "K25ERR")
                expected = (*K25_LIMITS, K25_SLOPE, K25_INTERCEPT, "TE_ONLY")
                unit = "dex" if hdu.name.endswith("_ERR") else "1"
                if (values.dtype.name != "float64" or hdu.header.get("SECTION") != "measurement"
                        or hdu.header.get("BUNIT") != unit
                        or any(tuple(hdr.get(k) for k in cards) != expected for hdr in (head, hdu.header))):
                    raise ValueError("Invalid K25 calibration or error metadata")
            if is_nebular and version in GAS_BR24_FROM_NII_VERSIONS and hdu.name in BR24_FROM_NII:
                expected_error = None if version == "0.48" else "TE_ONLY"
                if (values.dtype.name != "float64" or hdu.header.get("SECTION") != "measurement"
                        or hdu.header.get("BUNIT") != "K" or hdu.header.get("SCALE") != "linear"
                        or hdu.header.get("PHYSUNIT") != "K"
                        or any((hdr.get("BR24MIN"), hdr.get("BR24MAX")) != BR24_NII_LIMITS
                               or hdr.get("BR24ERR") != expected_error
                               for hdr in (head, hdu.header))):
                    raise ValueError("Invalid BR24 inferred temperature metadata")
            if is_nebular and version in GAS_OXYGEN_VERSIONS and hdu.name in oxygen_flags.SPECS:
                spec = oxygen_flags.SPECS[hdu.name]
                if (values.dtype.name != spec["dtype"] or hdu.header.get("SECTION") != "measurement"
                        or hdu.header.get("BUNIT") != spec["unit"] or hdu.header.get("SCALE") != spec["scale"]
                        or hdu.header.get("PHYSUNIT") != spec["physical_unit"]):
                    raise ValueError("Invalid oxygen measurement metadata")
                if not revised_temperatures:
                    cards = {"OXYNMC": nitrogen_errors.DRAWS, "OXYSEED": nitrogen_errors.SEED,
                             "OXYERR": "MAXEXC", "OXYSUM": "QUAD", "CUT_SN": record["settings"][family]["cut"]}
                    if hdu.name.removesuffix("_ERR") in (O_DPLUS, O_TOTAL):
                        cards.update(BR24MIN=BR24_NII_LIMITS[0], BR24MAX=BR24_NII_LIMITS[1])
                    if any(hdr.get(k) != v for hdr in (head, hdu.header) for k, v in cards.items()):
                        raise ValueError("Invalid oxygen measurement metadata")
            if is_nebular and version == "0.43" and hdu.name == density_flags.FIELD:
                if (hdu.header.get("SECTION") != "quality" or hdu.header.get("MISSCODE") != NOT_EVALUATED
                        or hdu.header.get("SCALE") != "bitmask"):
                    raise ValueError("Invalid NE_SII_FLAG metadata")
            if is_nebular and version == "0.29" and hdu.name == "PYQZ_FLAG":
                if (hdu.header.get("SECTION") != "quality" or hdu.header.get("MISSCODE") != NOT_EVALUATED
                        or hdu.header.get("EXCCODE") != pyqz_flags.EXCEPTION
                        or hdu.header.get("NOCODE") != pyqz_flags.NO_CODE):
                    raise ValueError("Invalid PYQZ_FLAG metadata")
            if is_nebular and version in GAS_PYQZ_REPORT_VERSIONS and hdu.name in pyqz_flags.REPORTED:
                if (hdu.header.get("SECTION") != "measurement"
                        or any(h.get("QZOFFLIM") != pyqz_flags.SUGGESTED_LIMIT or h.get("QZOFFAPP") is not False
                               for h in (head, hdu.header))
                        or (hdu.name == pyqz_flags.OFFGRID and hdu.header.get("BUNIT") != "%")):
                    raise ValueError(f"Invalid pyqz metadata for {hdu.name}")
            if is_nebular and version in GAS_JY22_REPORT_VERSIONS and hdu.name in jy22_flags.ALL_FIELDS:
                if (hdu.header.get("SECTION") != "measurement"
                        or any(h.get("JY22EDGE") is not True or h.get("JY22APP") is not False
                               or h.get("JY22CUT") != jy22_flags.CHI2_MAX for h in (head, hdu.header))):
                    raise ValueError(f"Invalid JY22 metadata for {hdu.name}")
                if version in GAS_JY22_ERROR_VERSIONS and (
                    any(h.get(card) != expected for h in (head, hdu.header)
                        for card, (expected, _) in jy22_flags.SUMMARY_CARDS.items())
                    or (hdu.name.endswith("_ERR") and hdu.header.get("BUNIT") != "dex")
                ):
                    raise ValueError(f"Invalid JY22 grid or uncertainty for {hdu.name}")
                if version in GAS_JY22_Q_VERSIONS and (
                    (not revised_models and any(h.get("JY22LOGC") != jy22_flags.LOG_C for h in (head, hdu.header)))
                    or head.get("JY22OFF") != jy22_flags.DEPLETION
                    or (hdu.name == jy22_flags.LOG_Q and (
                        hdu.header.get("BUNIT") != "1" or hdu.header.get("PHYSUNIT") != "cm/s"
                        or hdu.header.get("SCALE") != "log10"))
                ):
                    raise ValueError(f"Invalid JY22 conversion metadata for {hdu.name}")
            if is_nebular and version in GAS_NB_REPORT_VERSIONS and hdu.name in nb_flags.ALL_FIELDS:
                if (hdu.header.get("SECTION") != "measurement"
                        or any(h.get("NBCHILIM") != nb_flags.SUGGESTED_LIMIT or h.get("NBCHIAPP") is not False
                               for h in (head, hdu.header))):
                    raise ValueError(f"Invalid NebulaBayes metadata for {hdu.name}")
                if version in GAS_NB_MODE_VERSIONS and any(
                    h.get("NBESTIM") != "MODE" or (not revised_models and h.get("NBLOGC") != nb_flags.LOG_C)
                    for h in (head, hdu.header)
                ):
                    raise ValueError(f"Invalid NebulaBayes estimator for {hdu.name}")
                if version in GAS_NB_ERROR_VERSIONS and (
                    any(h.get("NBERRTYP") != "SYM_MODE" or h.get("NBERRP") != nb_flags.CREDIBLE_MASS
                        for h in (head, hdu.header))
                    or (hdu.name.endswith("_ERR") and hdu.header.get("BUNIT") != "dex")
                ):
                    raise ValueError(f"Invalid NebulaBayes uncertainty for {hdu.name}")
            if layout is not None:
                _verify_image(hdu, layout, info)
            name = hdu.name
            if is_nebular and version not in GAS_PG16_VERSIONS:
                name = imported_gas_name(name)
            if is_nebular and version not in GAS_REDDENING_VERSIONS:
                name = GAS_REDDENING_NAMES.get(name, name)
            if hdu.name in info["masks"]:
                if values.dtype != np.uint8 or not np.isin(values, (0, 1)).all():
                    raise ValueError(f"Invalid selection {hdu.name}")
                values = masks[name] = values.astype(bool)
            values.flags.writeable = False
            images[name] = values
    if is_ew and "PROXY_EWHA" in images:
        aliases["EW_HA"] = "PROXY_EWHA"
    if is_ew and version in EW_COUNT_VERSIONS:
        if version not in EW_PRIMARY_VERSIONS and head.get("MAXCOUNT") != info["metadata"].get("max_count"):
            raise ValueError("Inconsistent EW MAXCOUNT")
        count = ew_counts.restore(images["CONT_HA_MEAN"], info["metadata"])
        if version in EW_ERROR_VERSIONS:
            _check_ew_pair(images, info["metadata"])
        # Preserve the reader's original field order for existing EW consumers.
        images = {ew_counts.FIELD: count, **images}
    if is_nebular:
        if version in GAS_SFR_VERSIONS and (
                "HII" not in masks or "SFR_HA" not in images
                or not np.array_equal(masks["SFR_UPPER"], sfr_upper(images["SFR_HA"], masks["HII"]))):
            raise ValueError("SFR_UPPER must select exactly the finite SFR_HA values outside HII")
        derived = {}
        if version in GAS_DENSITY_LIMIT_VERSIONS and "NE_SII" in images:
            plasma = info["metadata"]["plasma"]
            if version in GAS_DENSITY_FLAG_VERSIONS:
                derived.update(density_flags.restore(images, info["metadata"]))
            if version in GAS_NII_TEMPERATURE_VERSIONS and ("TE_NII" in images or "SIII_TE_VALID" in masks):
                derived.update(temperature_flags.restore(images, info["metadata"],
                                                        joint=version in GAS_NII_MC_VERSIONS,
                                                        k25=version in GAS_K25_VERSIONS))
            if version in GAS_BR24_FROM_NII_VERSIONS and "TE_NII" in images:
                pair = br24_from_nii(images["TE_NII"], images["TE_NII_ERR"], legacy_error=version == "0.48")
                for name, predicted in zip(BR24_FROM_NII, pair, strict=True):
                    if not np.array_equal(images[name], predicted, equal_nan=True):
                        raise ValueError(f"Inconsistent inferred temperature {name}")
            if version in GAS_OXYGEN_VERSIONS and oxygen_flags.KEY in info["metadata"]:
                derived.update(oxygen_flags.restore(images, info["metadata"], derived))
            density_masks = {**masks, **derived}
            for card, key in (("NER20", "lookup_max_ratio"), ("NERLOW", "low_density_ratio"),
                              ("NETEMP", "temperature_k"), ("NEFLOOR", "floor_cm3")):
                if card not in head or head[card] != plasma.get(key):
                    raise ValueError(f"Inconsistent [S II] density header {card}")
            if version in GAS_BOUNDED_DENSITY_VERSIONS:
                if (plasma.get("density_solver") != "monotone-brentq"
                        or head.get("NEMAX") != plasma.get("lookup_max_density_cm3")
                        or head.get("NERMIN") != plasma.get("lookup_min_ratio")
                        or not (0. < head.get("NERMIN", 0.) < head["NER20"])
                        or head.get("NEMAX", 0.) <= head["NEFLOOR"]):
                    raise ValueError("Inconsistent [S II] monotonic branch")
                ne = images["NE_SII"]
                if np.any((ne < head["NEFLOOR"]) | (ne > head["NEMAX"])):
                    raise ValueError("Density outside the [S II] lookup range")
            if version in GAS_CAPPED_DENSITY_VERSIONS:
                if (head.get("NEBOUNDS") != "CLIP" or plasma.get("density_bounds") != "clip"
                        or head.get("NEERRTYP") != "MAXEXC" or plasma.get("density_error") != "max-excursion"):
                    raise ValueError("Inconsistent [S II] density cap or error prescription")
                error = images["NE_SII_ERR"]
                possible = np.maximum(ne - head["NEFLOOR"], head["NEMAX"] - ne)
                if (not np.array_equal(np.isnan(error), np.isnan(ne) | density_masks["NE_SII_ERR_MISSING"])
                        or np.any((error < 0.) | (error > possible))):
                    raise ValueError("Inconsistent capped [S II] density error")
            if version in GAS_SII_COVARIANCE_VERSIONS:
                if (head.get("NECOV") != "SHARED" or plasma.get("density_reddening") != "shared-decrement"
                        or plasma.get("density_floor_draws") != head.get("BDNMC")
                        or plasma.get("density_floor_seed") != balmer_seed):
                    raise ValueError("Inconsistent [S II] reddening propagation")
            if version in GAS_PLASMA_SN_VERSIONS:
                if (head.get("FLAGMODE" if revised_detection else "PLASMODE") != "SN"
                        or plasma.get("plasma_detection") != "sn-only"
                        or head.get("CUT_SN") != record["settings"][family]["cut"]):
                    raise ValueError("Inconsistent plasma detection prescription")
                _check_plasma_detections(images, density_masks)
            derived.update(reconstruct_density_limits(images, plasma))
        if version in GAS_PYQZ_REPORT_VERSIONS and pyqz_flags.OFFGRID in images:
            derived.update(pyqz_flags.restore(images, info["metadata"]))
        elif version == "0.29" and "PYQZ_FLAG" in images:
            derived.update(pyqz_flags.decode(images))
        if version in GAS_NB_REPORT_VERSIONS and nb_flags.RUNS in info["metadata"]:
            derived.update(nb_flags.restore(images, info["metadata"], version=version))
        if version in GAS_JY22_REPORT_VERSIONS and jy22_flags.RUNS in info["metadata"]:
            derived.update(jy22_flags.restore(images, info["metadata"], version=version))
        if version in GAS_MODEL_VERSIONS:
            derived.update(reconstruct_model_masks({**images, **derived}))
        if version in GAS_SFR_MAP_VERSIONS:
            flux = _ha_sfr_input(images, masks, record)
            config = record["settings"][family]
            luminosity = halpha_luminosity(flux, config["distance_mpc"])
            if not np.array_equal(images["SFR_HA"], config["sfr_coefficient"] * luminosity, equal_nan=True):
                raise ValueError("SFR_HA disagrees with the reconstructed H-alpha luminosity")
            luminosity.flags.writeable = False
            derived["L_HA"] = luminosity
        if version in GAS_LINE_VERSIONS:
            meta = info["metadata"]
            gas = record["settings"][family] if version in GAS_SN_VERSIONS else None
            derived.update(line_flags.decode(images, meta["coverage"]["lines"],
                                             meta.get(line_flags.EXCEPTIONS, {}), gas=gas))
        if version in GAS_SFR_ERROR_VERSIONS and "SFR_HA_ERR" in images:
            _check_sfr_errors(images, {**derived, "BALMER": masks["BALMER"]})
        if version in GAS_BPT_VERSIONS:
            rv = record["settings"][family]["rv"] if version in GAS_BPT_COVARIANCE_VERSIONS else None
            derived.update(reconstruct_bpt_diagnostics(images, {**masks, **derived}, version=version, rv=rv,
                                                       metadata=info["metadata"]))
        # Single-model comparisons can omit entire abundance families.
        if version in GAS_STRONG_VERSIONS and (
                "models" in info["metadata"] or any(k in images for k in strong_lines.ABUNDANCE_KEYS)):
            derived.update(reconstruct_strong_lines(images, version=version))
            if version in GAS_STRONG_ERROR_VERSIONS:
                _check_strong_errors(images, info["metadata"])
        if version in GAS_COMBINED_VERSIONS and ("models" in info["metadata"] or any("C20" in k for k in images)):
            derived.update(reconstruct_combined_c20(images, version=version))
            if version in GAS_INDIVIDUAL_VERSIONS:
                derived.update(reconstruct_individual_c20(images, version=version, masks=derived))
        images = _GasImages(images, aliases, derived)
        masks = _GasImages(masks, aliases, {k: v for k, v in derived.items() if v.dtype == bool})
    return FreshProduct(images, masks, sky, record, info["metadata"], aliases, head["SCHEMAV"])


def _check_ew_pair(images, metadata):
    """Check the reported error model and support without opening upstream files."""
    ew, err, continuum = (images[key] for key in ("EW_HA", "EW_HA_ERR", "CONT_HA_MEAN"))
    if (metadata.get("ew_error_method") != EW_ERROR_METHOD or "flux_error_extension" not in metadata
            or np.any(np.isfinite(ew) & ~(np.isfinite(continuum) & (continuum > 0)))
            or np.isinf(ew).any() or np.isinf(err).any()
            or np.any(np.isfinite(err) & ((err <= 0) | ~np.isfinite(ew)))):
        raise ValueError("Inconsistent EW measurement or fixed-continuum error")
    source = metadata["flux_error_extension"]
    if source is None:
        if np.isfinite(err).any():
            raise ValueError("EW error without a line error source")
    elif (source != metadata["flux_extension"] + "_ERR"
          or not np.isfinite(metadata["flux_error_to_cgs"]) or metadata["flux_error_to_cgs"] <= 0):
        raise ValueError("Invalid EW line error source or units")


def product_entry(doc, family):
    """Resolve a selector to its stored name and entry without changing provenance."""
    current = canonical_module(family)
    if current in ARCHIVE_NAMES:
        record = doc["provenance"]
        selectors = {current, archive_family(current)}
        names = doc["products"].keys() & selectors
        settings = record.get("settings", {}).keys() & selectors
        label = "EW" if current == "ew" else "nebular"
        if len(names) != 1:
            raise ValueError(f"Missing or ambiguous {label} module in manifest")
        family, = names
        version = doc["products"][family].get("schema", record["schema"])
        expected = ew_primary.module_name if current == "ew" else gas_primary.module_name
        if family != expected(version):
            raise ValueError(f"{label} module does not match its schema")
        # Early gas manifests can predate module settings.
        if settings != names and (settings or current == "ew" or version in GAS_PRIMARY_VERSIONS):
            raise ValueError(f"Missing or ambiguous {label} module settings")
    return family, doc["products"][family]


def read_fresh(manifest, family):
    """Read one verified product using its current or historical selector."""
    path = require_file(Path(manifest))
    doc = json.loads(path.read_text())
    if (doc.get("profile") != PROFILE or doc.get("status") != "complete"
            or canonical_module(family) not in ("stellar", "nebular", "ew")):
        raise ValueError("Expected a complete private stellar, nebular or EW build")
    record = doc["provenance"]
    schema = load_schema()
    if record.get("schema") != schema.version:
        raise ValueError("Unsupported FRESH-1 schema")
    run = Run(**record["run"])
    family, info = product_entry(doc, family)
    if info["path"] != f"{run.run_id}_{family}.fits":
        raise ValueError("Invalid product path")
    return _read(path.parent / info["path"], family, info, record, schema.native_stellar, schema=schema)
