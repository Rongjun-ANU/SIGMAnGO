"""Shared draws and symmetric errors for the seven resolved non-C20 methods."""

import numpy as np
import pytest

from sigmango.config import GasSettings
from sigmango.coverage import WAVELENGTHS
from sigmango.io.fresh import _check_strong_errors
from sigmango.metallicity import strong_line_errors as mc, strong_lines as sl
from sigmango.nebular.extinction import calzetti, correct_resolved_lines
from sigmango.regions import BPT_LINES, line_quality


def calculate(flux, error, settings=GasSettings()):
    raw = {k: (np.atleast_2d(f).astype(float), np.atleast_2d(e).astype(float))
           for k, f, e in zip(BPT_LINES, flux, error, strict=True)}
    quality = {k: line_quality(*v, cut=settings.cut, noise=settings.noise, sn_only=True)
               for k, v in raw.items()}
    balmer = quality["HA6562"].good & quality["HB4861"].good
    _, _, corrected = correct_resolved_lines(raw, np.ones(balmer.shape), settings)
    maps, checks = sl.abundances(corrected)
    sl.require_detections(checks, {k: v.detected for k, v in quality.items()})
    errors, fractions = mc.measurement_errors(raw, balmer, maps, checks, settings)
    return maps, checks, errors, fractions


def test_n06_draw_inversion_matches_original_cubic_beyond_calibration():
    level = np.r_[np.linspace(-8., 8., 1501), sl._n06_log_ratio(np.array([7.05, 7.63, 9.23, 9.25])), np.nan]
    z = mc._invert_n06(level)
    np.testing.assert_allclose(z, sl._n06(level), rtol=0., atol=2.e-14)
    np.testing.assert_allclose(sl._n06_log_ratio(z), level, rtol=0., atol=4.e-14)


@pytest.mark.parametrize("a,settings", [(360., GasSettings()), (286., GasSettings()),
                                         (310., GasSettings(intrinsic=3.1, rv=3.8))])
def test_all_seven_against_explicit_correction_and_original_equations(a, settings):
    flux = np.array([a, 100., 65., 70., 45., 36.])
    error = np.array([15., 8., 3., 4., 2., 3.])
    maps, checks, errors, fractions = calculate(flux, error, settings)
    # Direct Calzetti correction of each draw in flux space. Compare with
    # the original full equations, including the per-ratio N06 root finder.
    z = np.random.default_rng(741).standard_normal((6, 32768))
    draws = flux[:, None] + error[:, None] * z
    k = calzetti([WAVELENGTHS[key] for key in BPT_LINES], settings.rv)
    ebv = 2.5/(k[1]-k[0]) * np.log10(np.maximum(draws[0]/draws[1]/settings.intrinsic, 1.))
    corrected = draws * 10.**(.4*k[:, None]*ebv)
    expected, _ = sl.abundances({key: (v, None) for key, v in zip(BPT_LINES, corrected, strict=True)},
                                apply_final_cut=False)
    for key in sl.ABUNDANCE_KEYS:
        assert checks[key + "_VALID"].item() and fractions[key].item() == 1.
        low, high = np.percentile(expected[key], (16, 84))
        centre = maps[key].item()
        assert errors[key + "_ERR"].item() == pytest.approx(max(centre-low, high-centre), abs=2.e-14)


def test_branch_crossing_uses_measured_centre_and_reselects_pg16():
    flux = np.array([3400., 1000., 228.4557833, 3062.5738737, 349.3162189, 253.2479809])
    error = flux * [.01, .01, .05, .02, .02, .02]
    maps, checks, errors, fractions = calculate(flux, error)
    key = "O_H_PG16_SCAL"
    assert checks["PG16_UPPER"].item() and fractions[key].item() == 1.
    assert maps[key].item() == pytest.approx(8.153808872533052, abs=1.e-12)
    assert errors[key + "_ERR"].item() == pytest.approx(.08686982442552349, abs=1.e-12)


def test_fixed_zero_does_not_require_missing_balmer_or_retest_lines():
    # N2S2_N06 needs neither Balmer line. N2 needs Hα but no Hβ.
    # [O III] at exactly S/N 3 is measured, including positive subthreshold draws.
    flux = np.array([[14., 14., 14., 14.], [5., np.nan, 5., 5.], [2., 2., 2., 2.],
                     [3., 3., 2.99, 3.], [1., 1., 1., 1.], [1., 1., 1., 1.]])
    error = np.broadcast_to(np.array([.1, .1, .1, 1., .1, .1])[:, None], flux.shape)
    _, checks, errors, fractions = calculate(flux, error)
    draws = np.random.default_rng(741).standard_normal((6, 32768))
    expected = np.mean(3. + draws[3] > 0.)
    for key in sl.ABUNDANCE_KEYS:
        use_o = "OIII5006" in sl.DIRECT_LINES[key]
        err = errors[key + "_ERR"][0]
        assert err[0] == err[3] and err[0] > 0.
        assert fractions[key][0, 0] == (expected if use_o else 1.)
        if use_o:
            assert np.isnan(err[1:3]).all() and not checks[key + "_VALID"][0, 2]
        else:
            np.testing.assert_equal(err, err[0])
    assert .99 < expected < 1.


def test_validity_applies_to_measurement_only_and_undefined_draws_are_local(monkeypatch):
    # In the second draw a negative [S II] component invalidates only
    # sulphur methods. [N II] crosses the N2 upper bound in the third.
    noise = np.zeros((6, 4))
    noise[4, 1], noise[2, 2], noise[1, 3] = -15., 25., -10.
    class Fixed:
        def standard_normal(self, shape):
            assert shape == noise.shape
            return noise
    monkeypatch.setattr(mc, "DRAWS", noise.shape[1])
    monkeypatch.setattr(mc.np.random, "default_rng", lambda seed: Fixed())
    flux = np.array([320., 100., 65., 70., 45., 36.])
    error = np.array([12., 12., 10., 6., 4., 3.])
    maps, _, errors, fractions = calculate(flux, error)
    for key, lines in sl.DIRECT_LINES.items():
        assert fractions[key].item() == (.5 if "SII6716" in lines else .75)
    assert errors["O_H_N2_PP04_ERR"].item() > .5
    # No usable shared decrement in any draw. Retain the measured solution.
    noise[1] = -10.
    again, _, errs, fracs = calculate(flux, error)
    for key in maps:
        np.testing.assert_equal(again[key], maps[key])
        assert np.isnan(errs[key + "_ERR"]).all() and fracs[key].item() == 0.


def test_repeated_fits_and_masks_are_independent_of_grid_order_and_batch(monkeypatch):
    flux = np.array([[360., 14., 360., np.nan], [100., 5., 100., np.nan],
                     [65., 2., 65., np.nan], [70., 3., 70., np.nan],
                     [45., 1., 45., np.nan], [36., 1., 36., np.nan]])
    err = flux*.1
    first = calculate(flux, err)[2]
    monkeypatch.setattr(mc, "_BATCH", 1)
    second = calculate(flux[:, ::-1], err[:, ::-1])[2]
    for key, result in first.items():
        assert result[0, 0] == result[0, 2] and np.isnan(result[0, 3])
        np.testing.assert_allclose(result, second[key][:, ::-1], rtol=0., atol=1.e-14)


def test_reader_error_support_including_no_draws():
    counts = dict.fromkeys(sl.ABUNDANCE_KEYS, 1)
    metadata = {"strong_line_no_draws": counts}
    images = {k: np.array([[8., 8.2, np.nan]]) for k in counts}
    images.update({k + "_ERR": np.array([[.02, np.nan, np.nan]]) for k in counts})
    _check_strong_errors(images, metadata)
    for bad in ([.02, np.nan, .05], [.02, .03, np.nan], [-.02, np.nan, np.nan], [np.inf, np.nan, np.nan]):
        with pytest.raises(ValueError, match="O_H_D16"):
            _check_strong_errors(dict(images, O_H_D16_ERR=np.array([bad])), metadata)
