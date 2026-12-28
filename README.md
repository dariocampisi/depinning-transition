# Depinning transition of an elastic line

ANP numerical project · 1+1 dimensional quenched Edwards–Wilkinson dynamics

**First question.** How can we distinguish genuine pinning from a very slow transient in a finite simulation? A flat line can move at first on either side of the threshold. Compare the time evolution of speed, width and spatial correlations before deciding which regime a run reaches.

## Series 02 · Does the shape of the disorder matter?

At matched force variance, the estimated depinning threshold rises from **0.8955 to 0.9534** when we switch from uniform to Gaussian force knots. The geometry scales similarly in the two media. The estimates use 8,192 sites and observation times up to 16,384. Finite-time effects remain visible.

[Results and reproduction instructions](scaling/README.md) · [Six captioned figures](figures02/scaling-figures.pdf) · [Individual PDF, SVG and PNG plots](figures02/) · [Ensembles and fits](data02/)

![Finite-time thresholds and scaling at six times](figures02/10_summary.png)

## First numerical results

The longest relaxation runs give a **finite-time threshold near 0.895** for unit-strength uniform random-field disorder. The [experiment notes](relaxation/README.md) include uncertainties, convergence checks and commands.

[Figure collection](figures/depinning-figures.pdf) · [Animation](figures/motion.mp4) · [Per-sample data and CSV summaries](results/)

![One interface under three different driving forces](figures/01_motion.png)

## Start here

- [Research plan and validation record](docs/plan.md)
- [Physical assumptions, units and discretization](docs/model.md)
- [Annotated references and erratum](docs/references.md)

## Reproduce the checks

For the complete test suite use a C compiler and Python on Linux or macOS. From the repository root, run

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m experiments.convergence
```

Tested with Python 3.12.16 and NumPy 2.3.5. The checks use small arrays and do not require a GPU. The reference implementation is designed for reading and comparison with future optimized implementations. It uses finite, nonrepeating tables. Changing table dimensions changes how the random stream is assigned to columns. Keep dimensions fixed for paired comparisons.

## Current scope

The repository includes quenched random-field and random-bond media, a deterministic Euler step, single-sample diagnostics and a short-time validation experiment. The first scans measure finite-time behaviour. The thermodynamic limit and asymptotic exponents remain open. Each additional experiment should have a reproducible command and a concise record of what was tested, including inconclusive results.

## Minimal example

```python
import numpy as np
from depinning.disorder import landscape
from depinning.dynamics import rhs, step
from depinning.observables import measure

medium = landscape(128, seed=7, kind="RF", law="uniform")
h = np.zeros(128)
for _ in range(200):
    h = step(h, drive=0.5, medium=medium, dt=0.025)
data = measure(h, rhs(h, 0.5, medium))
print(data["v"], np.sqrt(data["width2"]))
```

The example is one realization at one time. Its speed alone cannot identify the phase.
