"""Fresh gas maps on the original spatial bins."""

import numpy as np

from .classification import classify
from .extinction import correct_resolved_lines
from .lines import read_gas, spatial_keep
from .sfr import calculate_sfr, sfr_errors
from ..io import bpt_errors
from ..metallicity import c20_maps, direct_method, strong_line_errors, strong_lines
from ..models import gas as gas_models
from ..models.inputs import prepare_inputs
from ..regions import BPT_LINES


def prepare_gas(inputs, config, bins, grid, settings, *, floor_log_ha_out=None):
    """Read and classify the native measurements before any derived-property fits."""
    keep = spatial_keep(inputs["mask"], bins, grid)
    gas = read_gas(inputs["gas_bin"], config, bins, grid, keep)
    ebv, err, lines = correct_resolved_lines(gas.raw, gas.velocity, settings, floor_log_ha_out=floor_log_ha_out)
    layers, chosen, zero = classify(bins, keep, gas.raw, lines, settings, ebv=ebv)
    models = prepare_inputs(bins, gas.raw, lines, layers)
    return gas, ebv, err, lines, layers, chosen, models, zero


def compute_gas(inputs, config, bins, grid, settings, *, progress=None):
    floor_log_ha = np.empty(bins.shape)
    gas, ebv, err, lines, layers, chosen, models, zero = prepare_gas(
        inputs, config, bins, grid, settings, floor_log_ha_out=floor_log_ha)
    rates, geometry = calculate_sfr(chosen, gas.header, settings)
    rates.update(sfr_errors(rates, lines["HA6562"], layers, ebv, floor_log_ha))
    del floor_log_ha
    metals, flags = strong_lines.abundances(lines)
    strong_lines.require_detections(flags, {k: layers[k + "_DETECTED"] for k in BPT_LINES})
    errors, fractions = strong_line_errors.measurement_errors(gas.raw, layers["BALMER"], metals, flags, settings)
    # Keep per-spectrum fractions internal. Record how often an accepted
    # measurement had no finite draw so the reader can check error coverage.
    empty = {k: int(np.count_nonzero(v == 0.)) for k, v in fractions.items()}
    del fractions
    images = dict(**layers, **gas.native_classes, **flags, GAS_E_BV=ebv, GAS_E_BV_ERR=err)
    for line, (flux, error) in lines.items():
        images[line + "_FLUX_CORR"] = flux
        images[line + "_FLUX_ERR_CORR"] = error
    images.update(HA_SFR_INPUT=chosen, **rates, **metals, **errors)

    def report(done, total, pixel):
        progress("C20", done, total, int(bins.flat[pixel]))

    images.update(c20_maps.calculate(gas.raw, lines, layers, settings, progress=report if progress else None))
    plasma, recipe = direct_method.calculate(gas.coverage, gas.raw, lines, gas.velocity,
                                             rv=settings.rv, intrinsic=settings.intrinsic,
                                             cut=settings.cut, noise=settings.noise, lookup=inputs["sii_lookup"])
    images.update(plasma)
    maps, fits, apertures = gas_models.calculate(models, layers, settings, inputs["jy22_grid"],
                                                 progress=progress)
    images.update(maps)
    metadata = dict(geometry=geometry, coverage=gas.coverage.describe(), c20=c20_maps.recipe(),
                    plasma=recipe, model_inputs=models.summary(), strong_line_no_draws=empty,
                    models=fits, integrated=apertures,
                    assumed_flux_units=gas.assumed_units,
                    spatial_bin_source="spatial_binning.BINID", gas_bin_source="gas_bin.BIN_ID",
                    matching_bin_grids=np.array_equal(bins, gas.gas_ids, equal_nan=True),
                    projected_only=settings.inclination_deg is None)
    metadata[bpt_errors.KEY] = bpt_errors.encode(zero)
    return images, metadata, gas.coverage
