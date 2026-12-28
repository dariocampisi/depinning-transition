"""Quenched random landscapes in units of one transverse knot spacing."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Landscape:
    kind: str
    knots: np.ndarray
    phase: np.ndarray
    origin: int
    slope_bound: float

    def _cell(self, h):
        h = np.asarray(h, dtype=float)
        if h.shape != self.phase.shape or not np.isfinite(h).all():
            raise ValueError("Expected one finite height per column")
        x = h + self.phase - self.origin
        if x.min() < 0 or x.max() >= self.knots.shape[1] - 1:
            raise IndexError("Height outside the frozen landscape")
        j = np.floor(x).astype(np.intp)
        i = np.arange(h.size)
        return i, j, x - j, self.knots[i, j], self.knots[i, j + 1]

    def force(self, h):
        _, _, p, left, right = self._cell(h)
        if self.kind == "RF":
            return left + p * (right - left)
        return -6 * p * (1 - p) * (right - left)

    def potential(self, h):
        """Energy density for diagnostics. RF integration costs O(table size)."""
        i, j, p, left, right = self._cell(h)
        if self.kind == "RB":
            return left + p**2 * (3 - 2 * p) * (right - left)
        area = 0.5 * (self.knots[:, :-1] + self.knots[:, 1:])
        integral = np.pad(area.cumsum(axis=1), ((0, 0), (1, 0)))
        return -integral[i, j] - left * p - 0.5 * (right - left) * p**2


def landscape(n, seed, *, kind="RF", law="uniform", strength=1., lo=-32, hi=128):
    """Fixed finite table. Heights in [lo, hi] are guaranteed to fit."""
    if n < 2 or hi <= lo or kind not in ("RF", "RB"):
        raise ValueError("Check number of sites, bounds and disorder kind")
    if strength < 0 or not np.isfinite(strength):
        raise ValueError("Strength must be finite and nonnegative")
    rng = np.random.default_rng(seed)
    phase = rng.random(n)
    shape = (n, hi - lo + 2)
    if law == "uniform":
        knots = rng.uniform(-np.sqrt(3), np.sqrt(3), shape)
    elif law == "gaussian":
        knots = rng.standard_normal(shape)
    else:
        raise ValueError("Use uniform or gaussian knots")
    knots *= strength * np.sqrt(1.5 if kind == "RF" else 5 / 12)
    bound = np.max(np.abs(np.diff(knots, axis=1))) * (1 if kind == "RF" else 6)
    knots.flags.writeable = phase.flags.writeable = False
    return Landscape(kind, knots, phase, lo, float(bound))
