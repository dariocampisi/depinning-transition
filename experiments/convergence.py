"""Paired step refinement at a common observation time. No critical fits."""
import numpy as np
from depinning.disorder import landscape
from depinning.dynamics import step


def compare(kind, drive, seed):
    n = 64
    medium = landscape(n, seed, kind=kind, lo=-16, hi=48)
    profiles = []
    for steps in (200, 400, 800):
        h = np.zeros(n)
        for _ in range(steps):
            h = step(h, drive, medium, 5 / steps)
        profiles.append(h)
    return [np.mean((a-b)**2) for a, b in zip(profiles, profiles[1:])]


if __name__ == "__main__":
    print("kind  drive  rms(h_0.025-h_0.0125)  rms(h_0.0125-h_0.00625)  ratio")
    for kind in ("RF", "RB"):
        for drive in (0.25, 1.5):
            pair = np.array([compare(kind, drive, s) for s in range(8)])
            coarse, fine = np.sqrt(pair.mean(axis=0))
            print(f"{kind:4s}  {drive:5.2f}  {coarse:21.6g}  {fine:23.6g}  {coarse/fine:5.2f}")
