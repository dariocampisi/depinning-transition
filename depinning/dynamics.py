"""Reference NumPy update with unit elastic coefficient and friction."""
import numpy as np


def rhs(h, drive, medium):
    laplacian = np.roll(h, -1) + np.roll(h, 1) - 2 * h
    return laplacian + drive + medium.force(h)


def step(h, drive, medium, dt):
    if not 0 < dt <= 1 / (2 + medium.slope_bound):
        raise ValueError("Step violates the conservative monotonicity bound")
    next_h = h + dt * rhs(h, drive, medium)
    medium._cell(next_h)  # Reject a final step beyond the stored landscape.
    return next_h


def energy(h, drive, medium):
    return np.sum(0.5 * (np.roll(h, -1) - h)**2 + medium.potential(h) - drive * h)
