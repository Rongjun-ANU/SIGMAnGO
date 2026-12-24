"""Joint raw-flux errors for the resolved [N II] temperature."""

import numpy as np

from ..coverage import WAVELENGTHS
from ..nebular.extinction import FLOOR_DRAWS, FLOOR_SEED, calzetti
from ..regions import BPT_LINES


DRAWS = FLOOR_DRAWS
SEED = FLOOR_SEED
LINES = ("HA6562", "HB4861", "SII6716", "SII6730", "NII5754", "NII6548", "NII6583")
EXPRESSION = "L(5755)/(L(6548)+L(6584))"
_BATCH = 8
_GRID = (513, 129)


def recipe():
    return dict(draws=DRAWS, seed=SEED, statistic="max-excursion-p16-p84",
                inputs="raw-tied-NII6548-6583", reddening="shared-decrement",
                solver="pyneb-log-grid", grid=list(_GRID), failures="omit-undefined")


class TemperatureGrid:
    """Invert the PyNeb emissivity ratio over the full collision table.

    The tabulation is local to a run and uses the same atom as the measured
    solve. Include every collision knot to resolve changes of slope. Do not
    extrapolate the ratio or clip a draw to the reporting interval.
    """

    def __init__(self, atom, density_grid):
        from scipy.interpolate import CubicSpline

        self.atom = atom
        knots = np.asarray(atom.getTemArray(keep_unit=False))
        t = np.unique(np.r_[knots, np.geomspace(knots.min(), knots.max(), _GRID[0])])
        n = np.geomspace(density_grid[0], density_grid[-1], _GRID[1])
        emissivity = atom.getEmissivity(t, n)

        def line(wave):
            upper, lower = atom.getTransition(wave)
            return emissivity[upper - 1, lower - 1]

        ratio = line(5755) / (line(6548) + line(6584))
        peak = np.argmax(ratio, axis=0)
        before = np.arange(len(t) - 1)[:, None] < peak
        delta = np.diff(ratio, axis=0)
        if (not np.all(np.isfinite(ratio) & (ratio > 0.))
                or np.any(delta[before] <= 0.) or np.any(delta[~before] > 0.)):
            raise ValueError("Unexpected PyNeb [N II] temperature branch")
        self.log_t, self.log_n = np.log(t), np.log(n)
        self.coefficients = CubicSpline(self.log_n, np.log(ratio.T)).c
        self.peak = peak
        self.maximum = np.log(ratio.max())

    def __call__(self, ratio, density):
        values = np.full(ratio.shape, np.nan)
        valid = np.isfinite(ratio) & (ratio > 0.) & np.isfinite(density) & (density > 0.)
        if not valid.any():
            return values
        r, n = np.log(ratio[valid]), np.log(density[valid])
        if np.any((n < self.log_n[0]) | (n > self.log_n[-1])):
            raise ValueError("Draw outside the capped [S II] density grid")
        j = np.searchsorted(self.log_n, n, side="right").clip(1, len(self.log_n)-1) - 1
        dx = n - self.log_n[j]

        def at(i):
            a, b, c, d = self.coefficients[:, j, i]
            return ((a*dx + b)*dx + c)*dx + d

        # The forward curve can turn down near 100,000 K at high density.
        # Below the final ratio there is one crossing. Above it, defer the
        # potentially double-valued tail to the original PyNeb solver.
        last = len(self.log_t) - 1
        upper = at(last)
        unique = (r >= at(0)) & (r <= upper)
        turn = np.minimum(self.peak[j], self.peak[j + 1]) < last
        tail = (r > upper) & turn & (r <= self.maximum)
        result = np.full_like(r, np.nan)
        if tail.any():
            # A single numerical failure must not lose other valid draws.
            a, b = ratio[valid][tail], density[valid][tail]
            try:
                result[tail] = self.atom.getTemDen(a, den=b, to_eval=EXPRESSION)
            except (ArithmeticError, ValueError, np.linalg.LinAlgError):
                for i, x, y in zip(np.flatnonzero(tail), a, b, strict=True):
                    try:
                        result[i] = self.atom.getTemDen(x, den=y, to_eval=EXPRESSION)
                    except (ArithmeticError, ValueError, np.linalg.LinAlgError):
                        pass
        # Locate adjacent temperatures at the actual drawn density, then
        # interpolate log T locally in log R. All searches run in parallel.
        lo = np.zeros(r.shape, dtype=np.intp)
        hi = np.full_like(lo, last)
        for _ in range(last.bit_length()):
            mid = (hi + lo) // 2
            below = (at(mid) < r) | (lo == mid)
            lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
        a, b = at(lo), at(hi)
        weight = np.divide(r - a, b - a, out=np.zeros_like(a), where=unique)
        result[unique] = np.exp(self.log_t[lo] + weight * (self.log_t[hi] - self.log_t[lo]))[unique]
        values[valid] = np.where(np.isfinite(result) & (result > 0.), result, np.nan)
        return values


def _ratios(fits, z, settings):
    """One measured Balmer decision and one draw for the tied nebular pair."""
    measured = fits[:, -1, None].astype(bool)
    fluxes = {}
    for i, line in enumerate(LINES):
        f, e = fits[:, 2*i:2*i+2].T[:, :, None]
        draw = f + e*z["NII6583" if line == "NII6548" else line]
        fluxes[line] = np.where(np.isfinite(draw) & (draw > 0.), draw, np.nan)
    k = {key: calzetti(WAVELENGTHS[key], settings.rv) for key in LINES}
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        bd = fluxes["HA6562"] / fluxes["HB4861"] / settings.intrinsic
        bd = np.where(measured, np.maximum(bd, 1.), 1.)
        # Cancel common factors before forming each ratio. Apply the two
        # nebular coefficients separately before summing the denominator.
        def relative(line, ref):
            return bd**((k[line] - k[ref]) / (k["HB4861"] - k["HA6562"]))

        sulphur = fluxes["SII6716"] / fluxes["SII6730"] * relative("SII6716", "SII6730")
        nebular = fluxes["NII6548"] * relative("NII6548", "NII6583") + fluxes["NII6583"]
        nitrogen = fluxes["NII5754"] * relative("NII5754", "NII6583") / nebular
    return sulphur, nitrogen


def normal_draws(extra=()):
    """Preserve the Balmer, BPT and nitrogen streams when adding other ions."""
    keys = (*BPT_LINES, "NII5754", *extra)
    normals = np.random.default_rng(SEED).standard_normal((len(keys), DRAWS))
    return dict(zip(keys, normals, strict=True))


def plasma_draws(fits, z, atom, grid, settings):
    """Yield aligned [S II] density and [N II] temperature draws in batches."""
    from scipy.interpolate import PchipInterpolator

    solve = TemperatureGrid(atom, grid[0])
    density, ratios = grid[0][::-1], grid[1][::-1]
    refine = PchipInterpolator(ratios, density, extrapolate=False)
    for start in range(0, len(fits), _BATCH):
        part = slice(start, start + _BATCH)
        s, r = _ratios(fits[part], z, settings)
        s[~np.isfinite(s) | (s <= 0.)] = np.nan
        n = np.interp(s, ratios, density)
        # Resolve the high-density branch on the same monotone [S II]
        # table without a separate scalar root search for every draw.
        high = (n >= 1.e4) & (s > ratios[0])
        n[high] = refine(s[high])
        yield part, n, solve(r, n)


def measurement_error(raw, balmer, centre, accepted, atom, grid, settings):
    """Return maximum excursions and finite fractions for accepted spectra."""
    if (balmer.shape != centre.shape or accepted.shape != centre.shape or centre.ndim != 2
            or accepted.dtype != bool or balmer.dtype != bool
            or any(np.shape(x) != centre.shape for k in LINES for x in raw[k])):
        raise ValueError("Expected aligned [N II] temperature inputs and Boolean masks")
    errors = np.full(centre.shape, np.nan)
    fraction = np.full(centre.shape, np.nan)
    fraction[accepted] = 0.
    # Missing errors on a component of a detected sum can leave the
    # central value intact. Never silently treat that component as exact.
    use = accepted.copy()
    for key in LINES:
        f, e = raw[key]
        usable = np.isfinite(f) & np.isfinite(e) & (e > 0.)
        use &= (usable | ~balmer) if key in ("HA6562", "HB4861") else usable
    if not use.any():
        return errors, fraction
    data = np.column_stack([x[use] for key in LINES for x in raw[key]] + [balmer[use]])
    data[~balmer[use], :4] = 0.  # Fixed E(B-V) = 0, regardless of Balmer draws.
    fits, index = np.unique(data, axis=0, return_inverse=True)
    bounds = np.full((2, len(fits)), np.nan)
    counts = np.empty(len(fits), dtype=int)
    for part, _, temperatures in plasma_draws(fits, normal_draws(), atom, grid, settings):
        counts[part] = np.isfinite(temperatures).sum(axis=1)
        ok = counts[part] > 0
        if ok.any():
            bounds[:, part][:, ok] = np.nanpercentile(temperatures[ok], (16, 84), axis=1)
    lo, hi = bounds[:, index.ravel()]
    errors[use] = np.maximum(centre[use] - lo, hi - centre[use])
    fraction[use] = counts[index.ravel()] / DRAWS
    return errors, fraction
