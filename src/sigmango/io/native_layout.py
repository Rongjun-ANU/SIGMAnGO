"""Physical order and storage types for the current native FITS products."""

from dataclasses import replace

from ..coverage import BR24_FROM_NII, LEGACY_NII_CHAIN, OXYGEN_NAMES, LineCoverage, oxygen_fields
from ..metallicity import c20_maps, curti20, strong_lines
from . import jy22_flags, nb_flags, oxygen_flags, pyqz_flags, temperature_flags
from .development import development_layout


EW_MEASUREMENTS = ("CONT_HA_MEAN", "EW_HA", "EW_HA_ERR")
GAS_FRONT = ("BALMER", "NII_BPT", "SII_BPT", "HII", "HII+COMP", "SFR_UPPER")
GAS_MASKS = ("BALMER", "HII", "HII+COMP", "SFR_UPPER")
STRONG_ABUNDANCES = frozenset((*strong_lines.ABUNDANCE_KEYS, *curti20.ABUNDANCE_KEYS,
                               "O_H_COMBINED_C20", "O_H_COMBINED_C20_WEIGHTED"))
SFR_MAPS = ("SFR_HA", "SIGMA_SFR", "LOG_SIGMA_SFR")
SFR_PAIRS = tuple(k + suffix for k in SFR_MAPS for suffix in ("", "_ERR"))
SFR_ERROR_SPECS = {
    "SFR_HA_ERR": dict(unit="M_sun/yr", physical_unit="M_sun/yr", scale="linear", dtype="float64"),
    "SIGMA_SFR_ERR": dict(unit="M_sun/yr/kpc2", physical_unit="M_sun/yr/kpc2", scale="linear", dtype="float64"),
    "LOG_SIGMA_SFR_ERR": dict(unit="dex", physical_unit="dex", scale="log10 error", dtype="float64"),
}
STRONG_PAIRS = tuple(k + suffix for k in strong_lines.ABUNDANCE_KEYS for suffix in ("", "_ERR"))
C20_PAIRS = tuple(k + suffix for k in curti20.ABUNDANCE_KEYS for suffix in ("", "_ERR"))
C20_SPECS = {
    k: (dict(unit="1", physical_unit="1", scale="count", dtype="int16") if k in c20_maps.COUNTS
        else dict(unit="1", physical_unit="O/H", scale="12+log10", dtype="float64") if k in STRONG_ABUNDANCES
        else dict(unit="dex", physical_unit="dex", scale="log10 error", dtype="float64"))
    for k in (*C20_PAIRS, *c20_maps.MEASUREMENTS, *c20_maps.COUNTS)
}
STRONG_ERROR_SPECS = {
    k + "_ERR": dict(unit="dex", physical_unit="dex", scale="log10 error", dtype="float64")
    for k in strong_lines.ABUNDANCE_KEYS
}
GAS_ERROR_SPECS = {**SFR_ERROR_SPECS, **STRONG_ERROR_SPECS}
GAS_ALIASES = {"SF": "HII+COMP"}
# Translate archive specifications and earlier FRESH-1 files at import only.
GAS_REDDENING_NAMES = {"GAS_E_BV_BD": "GAS_E_BV", "GAS_E_BV_BD_ERR": "GAS_E_BV_ERR"}


def ew_layout(schema, band):
    """Inherit continuum units from the original Hα archive dictionary."""
    archive = development_layout(schema, band, "ewha")
    return replace(archive, quality=(), masks=(), measurements=EW_MEASUREMENTS)


def corrected_line_pairs(lines):
    """Native measurement order for the lines present in this product."""
    return [line + suffix for line in lines for suffix in ("_FLUX_CORR", "_FLUX_ERR_CORR")]


def gas_layout(layout):
    """Use archive field definitions for units only. Coverage selects whole pairs."""
    lines = layout.coverage.lines
    flags = {k + "_FLAG": dict(unit="1", physical_unit="1", scale="code", dtype="float32")
             for k in lines}
    quality = (*GAS_FRONT, *flags, *c20_maps.COUNTS)
    measurements = (*GAS_REDDENING_NAMES.values(), *corrected_line_pairs(lines),
                    *SFR_PAIRS, *STRONG_PAIRS, *C20_PAIRS, *c20_maps.MEASUREMENTS,
                    *pyqz_flags.REPORTED, *nb_flags.FIELDS, *jy22_flags.FIELDS,
                    "NE_SII", "NE_SII_ERR")
    inferred = {}
    if layout.coverage.supports("TE_NII"):
        ions = oxygen_fields(lines)
        measurements += (*temperature_flags.FIELDS, *temperature_flags.K25_FIELDS,
                         *BR24_FROM_NII, *ions)
        inferred = {name: dict(unit="K", physical_unit="K", scale="linear", dtype="float64")
                    for name in BR24_FROM_NII}
        inferred.update({name: oxygen_flags.SPECS[name] for name in ions})
    renamed = {**GAS_REDDENING_NAMES, pyqz_flags.OLD_OFFGRID: pyqz_flags.OFFGRID,
               **dict(zip(LEGACY_NII_CHAIN, BR24_FROM_NII, strict=True)), **OXYGEN_NAMES}
    sources = {renamed.get(k, k): v for k, v in layout.sources.items()}
    targets = {k: renamed.get(v, v) for k, v in layout.targets.items()}
    return replace(layout, quality=quality, masks=GAS_MASKS, measurements=measurements,
                   sources=sources, targets=targets,
                   additions={**layout.additions, **flags, **C20_SPECS, **inferred, **GAS_ERROR_SPECS,
                              **nb_flags.SPECS, **jy22_flags.SPECS})


def verify_gas_order(schema, band, info):
    """Derive the layout from available line pairs, independently of saved HDU names."""
    meta = info["metadata"]
    spec = meta["coverage"]
    names = [line + suffix for field, suffix in (("fluxes", "_FLUX"), ("errors", "_FLUX_ERR"))
             for line in spec[field]]
    coverage = LineCoverage.from_names(names, spec["lower"], spec["upper"])
    if coverage.upper != int(band) or coverage.describe() != spec:
        raise ValueError("Inconsistent native gas coverage")
    layout = gas_layout(development_layout(schema, band, "gas", coverage=coverage))
    if (tuple(info["order"]) != layout.order[1:] or tuple(info["masks"]) != layout.masks
            or tuple(info["quality"]) != layout.quality):
        raise ValueError("Unexpected native gas image order, masks or quality block")
    return layout


def field_spec(layout, key, *, mask=False):
    """Return BUNIT, SCALE, PHYSUNIT and the physical array dtype."""
    if mask:
        return "1", "boolean", "1", "uint8"
    if key in ("EW_HA", "EW_HA_ERR"):
        return "Angstrom", "linear", "Angstrom", "float64"
    if key == "O_H_NII_K25_ERR":
        return "dex", "log10 error", "dex", "float64"
    if key in layout.additions:
        spec = layout.additions[key]
        return spec["unit"], spec["scale"], spec["physical_unit"], spec["dtype"]
    source = layout.sources[key][0]
    return source.unit, source.scale, source.physical_unit, source.dtype
