"""Header-only primary for the spectral Hα equivalent width."""

from math import isclose, isfinite

from ..ew import REFERENCE_VAC_A, WINDOW_VAC_A, continuum_window
from .provenance import regular_identity


def module_name(version):
    """Keep the product name used when each manifest was fingerprinted."""
    return "ewha" if version in ("0.1", "0.2", "0.3", "0.4", "0.5") else "ew"


def primary(record, metadata, version):
    """Report the vacuum definition even for a fitted continuum on an air axis."""
    module = module_name(version)
    settings = record["settings"][module]
    air = "AWAV" in metadata["spectral_ctype"].upper()
    if (settings.get("rest_vacuum_a") != list(WINDOW_VAC_A)
            or settings.get("reference_a") != REFERENCE_VAC_A
            or metadata.get("window_is_air") is not air
            or any(not isclose(metadata[key], value, rel_tol=1e-13)
                   for key, value in zip(("rest_low_a", "rest_high_a", "rest_ref_a"),
                                         continuum_window(air), strict=True))):
        raise ValueError("Inconsistent EW continuum window in manifest")
    z = metadata["redshift"]
    if type(z) not in (float, int) or not isfinite(z) or z <= -1:
        raise ValueError("Invalid EW systemic redshift")
    head = regular_identity(module, record, metadata, version)
    head["REDSHIFT"] = (z, "Systemic redshift")
    head["EWFRAME"] = ("REST", "H-alpha equivalent width frame")
    head["EWLOVAC"] = (WINDOW_VAC_A[0], "[Angstrom] Rest vacuum window lower limit")
    head["EWHIVAC"] = (WINDOW_VAC_A[1], "[Angstrom] Rest vacuum window upper limit")
    head.add_comment("Shift the window by systemic redshift and the bin H-alpha velocity.")
    head.add_comment("Use observed H-alpha flux without dust correction or the SFR floor.")
    return head


def verify(header, record, info):
    """Check the physical definition, run identity and absence of obsolete cards."""
    expected = primary(record, info["metadata"], info["schema"])
    for key in expected:
        if key == "COMMENT":
            continue
        if key not in header or header.count(key) != 1:
            raise ValueError(f"Missing or duplicate EW header keyword {key}")
        value, actual = expected[key], header[key]
        if key == "REDSHIFT":
            # FITS decimal formatting can round a long systemic redshift.
            if type(actual) in (int, float) and isclose(value, actual, rel_tol=1e-13):
                continue
        elif actual == value:
            continue
        raise ValueError(f"Unexpected EW header keyword {key}")
    if header.get("NAXIS") != 0 or any(k in header for k in (
            "PROFILE", "BUILD", "PROVSHA", "METASHA", "MAXCOUNT", "VARIANT")):
        raise ValueError("Unexpected EW primary data or metadata")
