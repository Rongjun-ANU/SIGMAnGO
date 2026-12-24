"""H-alpha maps from the single, explicitly selected SFR input."""

from astropy import units as u
import numpy as np

from ..geometry import pixel_geometry
from ..regions import surface_density


def halpha_luminosity(flux, distance_mpc):
    """Luminosity in erg/s from the SFR-specific Hα flux, including its fallback."""
    distance = distance_mpc * u.Mpc
    return (flux * 1e-20 * u.erg / u.s / u.cm**2 * 4 * np.pi * distance**2).cgs.value


def sfr_fractional_error(sfr_ha, corrected_ha, layers):
    """Fractional Hα measurement error shared by the resolved SFR maps.

    Require a measured decrement and two usable fits, even when the
    assumed attenuation leaves a finite Hα error. SFR_UPPER affects
    interpretation only.
    """
    flux, error = corrected_ha
    ha, hb, balmer = layers["HA6562_DETECTED"], layers["HB4861_DETECTED"], layers["BALMER"]
    if (sfr_ha.ndim != 2 or any(v.shape != sfr_ha.shape for v in (flux, error, ha, hb, balmer))
            or any(v.dtype != bool for v in (ha, hb, balmer))):
        raise ValueError("Expected aligned SFR, Hα and Boolean Balmer detection maps")
    use = (balmer & ha & hb & np.isfinite(sfr_ha) & (sfr_ha > 0.)
           & np.isfinite(flux) & (flux > 0.) & np.isfinite(error) & (error > 0.))
    return np.divide(error, flux, out=np.full(sfr_ha.shape, np.nan), where=use)


def sfr_errors(rates, corrected_ha, layers, ebv, floor_log_ha):
    """Measurement errors at fixed conversion and geometry, including upper limits."""
    rate, density = rates["SFR_HA"], rates["SIGMA_SFR"]
    fraction = sfr_fractional_error(rate, corrected_ha, layers)
    if any(v.shape != rate.shape for v in (density, ebv, floor_log_ha)):
        raise ValueError("Expected aligned SFR and Balmer error maps")
    use = np.isfinite(fraction)
    zero = use & (ebv == 0.)
    if (not np.all(np.isfinite(ebv[use]) & (ebv[use] >= 0.))
            or not np.all(np.isfinite(floor_log_ha[zero]) & (floor_log_ha[zero] >= 0.))):
        raise ValueError("Missing reddening or paired log Hα errors for detected Balmer lines")
    log_error = fraction / np.log(10.)
    log_error[zero] = floor_log_ha[zero]
    return dict(SFR_HA_ERR=rate * fraction, SIGMA_SFR_ERR=density * fraction,
                LOG_SIGMA_SFR_ERR=log_error)


def calculate_sfr(flux, header, settings):
    lum = halpha_luminosity(flux, settings.distance_mpc)
    sfr = settings.sfr_coefficient * lum
    geometry = pixel_geometry(header, settings)
    density = surface_density(sfr, **geometry)
    with np.errstate(divide="ignore", invalid="ignore"):
        log_density = np.log10(density)
    return dict(L_HA=lum, SFR_HA=sfr, SIGMA_SFR=density, LOG_SIGMA_SFR=log_density), geometry
