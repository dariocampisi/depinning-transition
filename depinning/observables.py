"""Single-realization measurements in lattice units."""
import numpy as np


def measure(h, dhdt):
    centered = h - np.mean(h)
    q = 2 * np.pi * np.fft.rfftfreq(len(h))
    spectrum = np.abs(np.fft.rfft(centered))**2 / len(h)
    return dict(v=np.mean(dhdt), width2=np.mean(centered**2), q=q, S=spectrum)
