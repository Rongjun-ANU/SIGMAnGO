"""Primary header and manifest checks for a resolved gas file."""

from math import isclose

from astropy.io import fits

from ..coverage import BR24_FROM_NII, O_DPLUS, O_PLUS, O_TOTAL
from ..metallicity import (c20_maps, curti20, direct_method, nitrogen_errors, oxygen_errors,
                           strong_line_errors, strong_lines)
from ..metallicity.direct_method import SII_REFINE_FROM, SII_TEMPERATURE
from ..models import jy22, nebulabayes, pyqz
from ..modules import nebular_settings
from ..nebular.extinction import FLOOR_DRAWS
from . import jy22_flags, nb_flags, oxygen_flags, pyqz_flags, temperature_flags
from .provenance import regular_identity


NEBULAR_SCHEMA = "0.58"
NEBULAR_VERSIONS = (NEBULAR_SCHEMA,)
OLD_MODEL_CARDS = ("PYQZSEED", "JY22SHA", "NBLOGC", "JY22LOGC")
IONISATION_FIELDS = frozenset(
    f"LOG_{quantity}_{model}{suffix}"
    for model in ("PYQZ", "NEBULABAYES", "JY22")
    for quantity in ("Q", "U")
    for suffix in ("", "_ERR")
)


def module_name(version):
    """Gas products through 0.57 keep their original on-disk identity."""
    return "nebular" if version in NEBULAR_VERSIONS else "gas"


def identity(record, metadata, version):
    """Use the versions and UTC build time recorded when the file was made."""
    return regular_identity(module_name(version), record, metadata, version)


def verify_identity(header, record, info):
    """Check each identity once, including any keyword suffix in the run ID."""
    expected = identity(record, info["metadata"], info["schema"])
    for key, value in expected.items():
        if key not in header or header.count(key) != 1 or header[key] != value:
            raise ValueError(f"Unexpected gas header keyword {key}")
    if any(key in header for key in ("PROFILE", "BUILD", "PROVSHA", "METASHA", "VARIANT")):
        raise ValueError("Unexpected gas metadata in primary header")


def sfr_calibration(record, metadata):
    """Describe the measured wavelength range and fixed SFR conversion inputs."""
    cfg = nebular_settings(record)
    coverage, geometry = metadata["coverage"], metadata["geometry"]
    head = fits.Header()
    head["LMIN"] = (coverage["lower"], "[Angstrom] Rest-frame gas fit lower limit")
    head["LMAX"] = (coverage["upper"], "[Angstrom] Rest-frame gas fit upper limit")
    head["DIST_MPC"] = (cfg["distance_mpc"], "[Mpc] Adopted distance")
    head["AREAKPC2"] = (geometry["area_kpc2"], "[kpc2] Projected area per spaxel")
    head["INCLDEG"] = (cfg["inclination_deg"], "[deg] Inclination, undefined if unavailable")
    head["Q0"] = (cfg["q0"], "Intrinsic disc thickness")
    head["INCLFACT"] = (geometry["inclination_factor"], "Surface density inclination factor")
    head["SFRIMF"] = (cfg["imf"], "IMF for H-alpha SFR calibration")
    head["SFRCOEF"] = (cfg["sfr_coefficient"], "H-alpha SFR, Msun/yr per erg/s")
    return head


def detections(record):
    """Record the two observed thresholds and the Balmer decrement assumptions."""
    cfg = nebular_settings(record)
    head = fits.Header()
    head["CUT_SN"] = (cfg["cut"], "Minimum observed S/N, inclusive")
    head["CUT_FLUX"] = (cfg["noise"], "[1e-20 erg/s/cm2] Minimum flux, inclusive")
    head["FLAGMODE"] = ("SN", "Line flags, BPT and plasma use S/N alone")
    head["DUSTLAW"] = (cfg["law"], "Gas attenuation law")
    head["R_V"] = (cfg["rv"], "Total-to-selective attenuation ratio")
    head["HAHB_INT"] = (cfg["intrinsic"], "Intrinsic H-alpha/H-beta and decrement floor")
    head["EBVND"] = (0.0, "[mag] Assumed gas E(B-V) if BALMER fails")
    head["BDNMC"] = (FLOOR_DRAWS, "Balmer draws for errors at measured E(B-V)=0")
    return head


def strong_line_calibration(metadata, *, has_errors):
    """Write both intervals in map units. Keep polynomial offsets and seeds in the manifest."""
    c20 = metadata.get("c20")
    if c20 != c20_maps.recipe():
        raise ValueError("Unexpected resolved C20 recipe or sampling settings")
    head = fits.Header()
    head["SLZMIN"] = (strong_lines.FINAL_RANGE[0], "Inclusive strong-line minimum in 12+log(O/H)")
    head["SLZMAX"] = (strong_lines.FINAL_RANGE[1], "Inclusive strong-line maximum in 12+log(O/H)")
    if has_errors:
        head["SLNMC"] = (strong_line_errors.DRAWS, "Raw flux draws per fit for seven non-C20 errors")
    head["C20RECP"] = (c20["id"], "MAUVE C20 calculation")
    head["O3S2DEN"] = (c20["o3s2_denominator"], "Balmer line dividing [S II] in O3S2")
    head["C20PRIOR"] = ("NONE", "8.69 is only the polynomial origin")
    head["C20ZMIN"] = (curti20.Z_RANGE[0], "C20 calibration minimum in 12+log(O/H)")
    head["C20ZMAX"] = (curti20.Z_RANGE[1], "C20 calibration maximum in 12+log(O/H)")
    head["C20NMC"] = (c20["draws"], "Joint refits per distinct spectrum")
    head["C20FRAC"] = (c20["secondary_fraction"], "Minimum secondary fraction for ambiguity")
    return head


def photoionisation(record, metadata):
    """Use the manifest for reproducibility and the header for the reported measurements."""
    qz, nb, jy = (module.RUNS in metadata for module in (pyqz_flags, nb_flags, jy22_flags))
    head = fits.Header()
    if "models" in metadata:
        models = metadata["models"]
        for name, driver, keys in (
            ("pyqz", pyqz, ("package", "draws", "seed", "log10_c_cm_s", "kde")),
            ("nebulabayes", nebulabayes, ("package", "grid_error")),
            ("jy22", jy22, ("grid_sha256", "shape", "depletion_dex", "chi2_max", "log10_c_cm_s")),
        ):
            recipe = models.get(name, {}).get("recipe", {})
            expected = driver.recipe()
            if any(recipe.get(k) != expected[k] for k in keys):
                raise ValueError(f"Unexpected {name} model recipe")
        if models["jy22"]["recipe"]["grid_sha256"] != record["inputs"].get("jy22_grid", {}).get("sha256"):
            raise ValueError("JY22 model grid disagrees with the input record")
        qz_recipe = models["pyqz"]["recipe"]
        nb_recipe = models["nebulabayes"]["recipe"]
        head["PYQZVER"] = (qz_recipe["package"], "pyqz version")
        head["PYQZDRAW"] = (qz_recipe["draws"], "Random realisations per pyqz fit")
        head["NBAYVER"] = (nb_recipe["package"], "NebulaBayes version")
        head["NBGRERR"] = (nb_recipe["grid_error"], "Fractional grid error in NB likelihood")
    elif qz and nb and jy:
        raise ValueError("Missing model recipes for complete gas product")
    # Partial comparison files can contain just one of the three models.
    if qz or nb or jy:
        head["LOGC_CGS"] = (pyqz.LOG_C, "log10(c in cm/s) for log q = log U + log c")
    if qz:
        head["PYQZEST"] = ("KDE", "Kernel density estimates and contour errors")
        head["QZOFFLIM"] = (pyqz_flags.SUGGESTED_LIMIT, "Suggested PYQZ_OFFGRID < QZOFFLIM [%]")
        head["QZOFFAPP"] = (False, "Writer applied the suggested off-grid cut")
    if nb:
        head["NBESTIM"] = ("MODE", "Peak of each one-dimensional marginal")
        head["NBERRTYP"] = ("SYM_MODE", "Symmetric distance from each marginal mode")
        head["NBERRP"] = (nb_flags.CREDIBLE_MASS, "Enclosed marginal posterior probability")
        head["NBCHILIM"] = (nb_flags.SUGGESTED_LIMIT, "Suggested NB_CHI2_RED <= NBCHILIM")
        head["NBCHIAPP"] = (False, "Writer applied the suggested chi-square cut")
    if jy:
        head["JY22CUT"] = (jy22_flags.CHI2_MAX, "Suggested JY22_CHI2_MIN <= JY22CUT")
        head["JY22APP"] = (False, "Writer applied the JY22 chi-square cut")
        head["JY22EDGE"] = (True, "Independent JY22 parameter edge rejection")
        head["JY22OFF"] = (jy22_flags.DEPLETION, "Add to gas O/H for pre-depletion value (dex)")
        for card, entry in jy22_flags.SUMMARY_CARDS.items():
            head[card] = entry
    return head


def model_extension_cards(name):
    """Keep the conversion on q and U pairs and the KDE convention on pyqz estimates."""
    if name in IONISATION_FIELDS:
        yield "LOGC_CGS"
    if name in pyqz_flags.REPORTED and name != pyqz_flags.OFFGRID:
        yield "PYQZEST"


def verify_photoionisation(header, record, info):
    _verify_cards(header, photoionisation(record, info["metadata"]))
    for key in OLD_MODEL_CARDS:
        if key in header:
            raise ValueError(f"Unexpected gas header keyword {key}")


def verify_model_extension(header, primary, name):
    expected = set(model_extension_cards(name))
    for key in (*OLD_MODEL_CARDS, "LOGC_CGS", "PYQZEST"):
        if key in expected:
            if key not in header or header.count(key) != 1 or header[key] != primary.get(key):
                raise ValueError(f"Invalid {key} for {name}")
        elif key in header:
            raise ValueError(f"Unexpected {key} for {name}")


def density(plasma, *, has_density):
    """Keep the physical [S II] limits in the header and solver refinement in the manifest."""
    if plasma.get("exact_threshold_cm3") != SII_REFINE_FROM:
        raise ValueError("Unexpected [S II] density refinement threshold in the manifest")
    if plasma.get("temperature_k") != SII_TEMPERATURE:
        raise ValueError("Unexpected [S II] inversion temperature in the manifest")
    head = fits.Header()
    head["PYNEB"] = (plasma["pyneb"], "PyNeb version used for plasma diagnostics")
    head["NETEMP"] = (plasma["temperature_k"], "[K] Fixed temperature for SII density")
    head["NEFLOOR"] = (plasma["floor_cm3"], "[cm-3] Adopted minimum SII density")
    head["NER20"] = (plasma["lookup_max_ratio"], "SII 6716/6731 at NEFLOOR and NETEMP")
    head["NERLOW"] = (plasma["low_density_ratio"], "SII 6716/6731 low-density limit at NETEMP")
    if has_density:
        head["NEMAX"] = (plasma["lookup_max_density_cm3"], "[cm-3] Adopted maximum SII density")
        head["NERMIN"] = (plasma["lookup_min_ratio"], "SII 6716/6731 at NEMAX and NETEMP")
        head["NEBOUNDS"] = ("CLIP", "Clip central and perturbed ratios to the table")
        head["NEERRTYP"] = ("MAXEXC", "Larger absolute density excursion from centre")
        head["NECOV"] = ("SHARED", "SII ratio uses one common Balmer decrement")
    return head


def verify_density(header, info):
    if "NEEXACT" in header:
        raise ValueError("Unexpected gas header keyword NEEXACT")
    expected = density(info["metadata"]["plasma"], has_density="NE_SII" in info["order"])
    # The reader compares ratios at the exact lookup endpoints when restoring masks.
    for key, value in expected.items():
        if key not in header or header.count(key) != 1 or header[key] != value:
            raise ValueError(f"Inconsistent [S II] density header {key}")


def temperature_calibration(plasma, order):
    """Describe the reported temperatures and abundances, checking both manifest recipes."""
    head = fits.Header()
    if "TE_NII" in order:
        if plasma.get("nitrogen_mc") != nitrogen_errors.recipe():
            raise ValueError("Invalid [N II] Monte Carlo settings in the manifest")
        head["TN2MIN"] = (temperature_flags.LIMITS[0], "[K] Minimum measured [N II] temperature")
        head["TN2MAX"] = (temperature_flags.LIMITS[1], "[K] Maximum measured [N II] temperature")
        head["TN2NMC"] = (plasma["nitrogen_mc"]["draws"], "Raw flux draws for [N II] temperature error")
        head["TN2ERR"] = ("MAXEXC", "Larger distance from measured Te to P16 or P84")
        head["K25MIN"] = (direct_method.K25_LIMITS[0], "[K] Inclusive minimum TE_NII for K25")
        head["K25MAX"] = (direct_method.K25_LIMITS[1], "[K] Inclusive maximum TE_NII for K25")
        head["K25SLOP"] = (direct_method.K25_SLOPE, "K25 slope per 10000 K")
        head["K25INT"] = (direct_method.K25_INTERCEPT, "K25 intercept in 12+log10(O/H)")
        head["K25ERR"] = ("TE_ONLY", "Propagate measured TE_NII_ERR only")
        # Compose the two fitted relations via [S III] without changing the numerical solver.
        slope = direct_method.BR24_OIII_SLOPE * direct_method.BR24_SIII_SLOPE
        intercept = (direct_method.BR24_OIII_SLOPE * direct_method.BR24_SIII_INTERCEPT
                     + direct_method.BR24_OIII_INTERCEPT)
        head["BR24MIN"] = (direct_method.BR24_NII_LIMITS[0], "[K] Inclusive minimum TE_NII for BR24")
        head["BR24MAX"] = (direct_method.BR24_NII_LIMITS[1], "[K] Inclusive maximum TE_NII for BR24")
        head["BR24SLOP"] = (slope, "Slope of inferred Te(O III) vs TE_NII")
        head["BR24INT"] = (intercept, "[K] Intercept of Te(O III) vs TE_NII")
        head["BR24ERR"] = ("TE_ONLY", "Inferred Te(O III) error from TE_NII_ERR only")
    if O_DPLUS in order or O_PLUS in order:
        if plasma.get("oxygen_mc") != oxygen_errors.recipe():
            raise ValueError("Invalid oxygen Monte Carlo settings in the manifest")
        head["OXYNMC"] = (plasma["oxygen_mc"]["draws"], "Joint oxygen draws per measured spectrum")
        head["OXYERR"] = ("MAXEXC", "Larger distance to P16 or P84")
        head["OXYSUM"] = ("QUAD", "Detection uses raw sum errors in quadrature")
    if O_PLUS in order:
        if plasma.get("oii_expression") != direct_method.OII_EXPRESSION:
            raise ValueError("Invalid red [O II] transitions in the manifest")
        head["OIIEXPR"] = (plasma["oii_expression"], "Four red [O II] transitions")
    return head


_NII = ("TN2MIN", "TN2MAX", "TN2NMC", "TN2ERR")
_K25 = ("K25MIN", "K25MAX", "K25SLOP", "K25INT", "K25ERR")
_BR24 = ("BR24MIN", "BR24MAX", "BR24SLOP", "BR24INT")
_OXYGEN = ("OXYNMC", "OXYERR", "OXYSUM")
_TEMPERATURE_CARDS = (*_NII, *_K25, *_BR24, "BR24ERR", *_OXYGEN, "OIIEXPR", "TN2SEED", "OXYSEED")


def temperature_extension_cards(name):
    """Only O++ and total O/H use the inferred temperature in the oxygen calculation."""
    if name in temperature_flags.FIELDS:
        return (*_NII, "CUT_SN")
    if name in temperature_flags.K25_FIELDS:
        return _K25
    if name in BR24_FROM_NII:
        return (*_BR24, "BR24ERR")
    if name in oxygen_flags.SPECS:
        relation = _BR24 if name.removesuffix("_ERR") in (O_DPLUS, O_TOTAL) else ()
        return (*_OXYGEN, "CUT_SN", *relation)
    return ()


def verify_temperature_cards(header, reference, name=None):
    """Check the exact calibration endpoints and reject old seed cards on every HDU."""
    expected = reference if name is None else temperature_extension_cards(name)
    for key in expected:
        if key not in header or header.count(key) != 1 or header[key] != reference[key]:
            raise ValueError(f"Invalid {key} for {name or 'gas primary'}")
    for key in _TEMPERATURE_CARDS:
        if key not in expected and key in header:
            raise ValueError(f"Unexpected {key} for {name or 'gas primary'}")


def verify_sfr_calibration(header, record, info):
    _verify_cards(header, sfr_calibration(record, info["metadata"]))


def verify_detections(header, record):
    _verify_cards(header, detections(record))
    for key in ("NOISE", "BDSEED", "PLASMODE"):
        if key in header:
            raise ValueError(f"Unexpected gas header keyword {key}")


def verify_strong_line_calibration(header, info):
    metadata = info["metadata"]
    has_errors = "O_H_D16_ERR" in info["order"]
    if has_errors and metadata.get("strong_line_seed") != strong_line_errors.SEED:
        raise ValueError("Unexpected strong-line sampling settings")
    _verify_cards(header, strong_line_calibration(metadata, has_errors=has_errors))
    for key in ("SLSEED", "C20FSEED", "C20CSEED", "C20XMIN", "C20XMAX"):
        if key in header:
            raise ValueError(f"Unexpected gas header keyword {key}")


def _verify_cards(header, expected):
    """Allow FITS decimal rounding while preserving undefined inclination."""
    for key in expected:
        if key not in header or header.count(key) != 1:
            raise ValueError(f"Missing or duplicate gas header keyword {key}")
        value, actual = expected[key], header[key]
        if isinstance(value, bool):
            if actual is value:
                continue
        elif isinstance(value, (float, int)):
            # A nonzero absolute tolerance could hide a wrong ~5e-42 SFR coefficient.
            if type(actual) in (int, float) and isclose(value, actual, rel_tol=1e-13, abs_tol=0.):
                continue
        elif actual == value:
            continue
        raise ValueError(f"Unexpected gas header keyword {key}")
