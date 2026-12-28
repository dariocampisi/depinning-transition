# Series 02 · Dynamic scaling and the shape of the disorder distribution

[Captioned figures](../figures02/scaling-figures.pdf) · [Data and estimates](../data02/) · [First campaign](../relaxation/README.md) · [Physical model](../docs/model.md)

## Question

If we change the distribution of microscopic forces while preserving their covariance, does the transition move? Can a single growing length still describe the geometry? All runs use harmonic nearest-neighbour elasticity, zero temperature, a flat start, periodic neighbours and no vertical repetition. The two media have independent columns, identical unit spacing, linear interpolation and a random phase for each column. Uniform and Gaussian knots both have variance 3/2, which gives unit pointwise force variance after phase averaging. They have different higher moments and tails. Gaussian refers to the knots, since interpolation mixes conditional variances.

## Findings

![Thresholds and a common scaling test](../figures02/10_summary.png)

The Gaussian force distribution raises the estimated threshold by **0.05785** (95% bootstrap interval 0.05497 to 0.06172), roughly 6.5% at matched force variance. The longest scans use 24 landscapes per medium and 8,192 sites. We use times 1,024 to 16,384 for the thresholds and 512 to 16,384 for the spectral fits. Each free fit uses the force nearest the estimated crossing.

| Force distribution at knots | Threshold (95% interval) | Force for spectrum | Dynamic exponent z | Roughness exponent ζ |
|---|---:|---:|---:|---:|
| Uniform | 0.89553 (0.89377–0.89736) | 0.895 | 1.458 (1.366–1.488) | 1.244 (1.214–1.259) |
| Gaussian | 0.95337 (0.95117–0.95670) | 0.954 | 1.462 (1.397–1.532) | 1.240 (1.209–1.257) |

The independent fits are consistent with common exponents over these scales. Figure 10 then tests the published exponents from [Ferrero, Bustingorry and Kolton](https://arxiv.org/abs/1211.7275) directly, keeping both exponents fixed. The slight vertical offset survives rescaling. Equal exponents allow microscopic amplitudes to differ.

- **Force selection.** The three-force Gaussian scan gave 0.95336, with 34% of bootstrap zeros outside the scanned range. Adding 0.957 on the same landscapes reduced this fraction to 2.05%. The extended estimate above uses all four drives. In [sensitivity.csv](../data02/sensitivity.csv) use the rows marked “g extended” for that threshold. The original central drives are 0.895 and 0.951.
- **Time and size.** At 2,048 sites the thresholds were 0.89269 and 0.94933. At 4,096 sites they were 0.89275 and 0.95015. Halving the time step on the small paired subset changed either threshold by at most 0.00005. The intervals in the table cover sample variation conditional on the chosen forces. They omit uncertainty from selecting the force, finite sizes, finite times and the fitting model.
- **Prediction.** Figures 6 and 7 keep the initial long runs at 0.895 and 0.948. On these runs the early-time scaling fit reduced the late-time RMS log error from 1.243 to 0.145 and from 1.346 to 0.158, respectively. Good spectral collapse alone cannot locate the threshold.
- **Velocity.** Figure 8 estimates the force derivative of log mean speed by a centred difference with total spacing 0.006. Its growth explains why tiny changes of drive matter increasingly at late times. Figure 9 shows how strongly the apparent decay exponent depends on the drive. This transient decay is distinct from the steady-state velocity exponent.
- **Next test.** Repeat the long runs on fresh landscapes around each crossing with finer force spacing. Compare at common times across sizes to separate time drift from size effects before quoting asymptotic exponents.

## Protocol

| Stage | Sites | Last time | Landscapes per law | Choice of forces |
|---|---:|---:|---:|---|
| Gaussian scout | 1024 | 1024 | 20, Gaussian only | 0.85 to 1.25 in steps of 0.025 |
| Matched scans | 2048 | 4096 | 36 | 0.886–0.902 and 0.928–0.960, step 0.004 |
| Half-step repeats | 2048 | 4096 | 12 | Same first 12 landscapes and three central forces per fit |
| Intermediate size | 4096 | 8192 | 24 | 0.891, 0.895, 0.899 and 0.944, 0.948, 0.952 |
| Initial long runs | 8192 | 16384 | 24 | 0.895 and 0.948 |
| Paired follow-up | 8192 | 16384 | Same 24 | 0.892, 0.898 and 0.951, 0.954, then 0.957 |

The original Gaussian choice came from the scout and the small scan. It gave a visibly steeper velocity decay than the uniform run. The follow-up probes higher Gaussian forces using the same seeds. This is an adaptive experiment. The extra trajectories are paired controls, not additional independent landscapes. All steps are 1/16 except the half-step runs at 1/32. The 1,228 trajectories include the scout and all repeats.

## Protocol for estimating a threshold

We average over the full ensemble. Define $v_t=2\langle \bar h(t)-\bar h(t/2)\rangle/t$ and $W^2=\langle\mathrm{var}_i(h_i)\rangle$. Fit the log slope versus time of $W/(t v_t)$ for each drive, then fit a straight line to those slopes against drive. Its zero gives a finite-time threshold, using the scaling relation of [Ferrero et al., Eq. 17](https://arxiv.org/abs/1211.7275) with a window average. The published paper has an [erratum](https://doi.org/10.1103/PhysRevE.87.069901). This method cannot independently confirm the exponent identity used to construct the ratio. For 2,048 sites we fit five equally spaced forces per distribution, restricting the Gaussian grid to 0.940–0.956. At 4,096 and 8,192 sites we use all three forces of each initial scan, then include a fourth in the extended Gaussian fit. Fit windows are recorded in the CSV tables. A change between sizes also includes changes in the drive grid and observation window.

## Fitting the spectra

For positive modes we average $|\sum_j h_j\exp(-iqj)|^2/L$ within logarithmic bins, then across landscapes. For every time we verify Parseval's identity on the unbinned spectrum. A critical line with a single growing correlation length should obey

$$
S(q,t)= q^{-(1+2\zeta)}\,\mathcal S\big(q(t/2048)^{1/z}\big).
$$

The reference time 2048 sets the horizontal units. We fit both powers from the spectra. For each trial $r=1/z$ from 0.52 to 0.84 in steps of 0.002, set $k=q(t/2048)^r$. Interpolate log mean intensity versus log wavenumber at 48 fixed, logarithmically spaced values of $k$ from 0.006 to 0.16. We reject extrapolation. At each scaled wavenumber, subtract the mean over times from the transformed log intensity $\log S+(1+2\zeta)\log q$. At fixed $r$ the best vertical power follows by linear least squares. Choose the pair with the smallest RMS residual across times and scaled wavenumbers. We allow no per-time normalization. Alternative windows and bands test sensitivity.

For a separate time prediction, fit only 512, 1024, 2048 and 4096. Use their mean transformed curve to predict the spectra at 8192 and 16384 and score in natural-log intensity units. Unscaled and literature predictions use the same scaled grid and time split. This tests prediction along the same trajectories. It is not a second independent sample of disorder.

## Reproduction

From the repository root, install the packages in requirements.txt and use a C compiler compatible with the [first campaign](../relaxation/README.md). The archived NPZ files suffice for reanalysis. The optional first command regenerates and replaces all measurements. Each large landscape may need about 1.2 GB of peak working memory, so lower WORKERS if necessary.

```sh
# Optional, computationally expensive
WORKERS=3 python -m scaling.ensemble scout ggrid ugrid umid gmid uhalf ghalf ularge glarge uplus gplus gouter
# Checks and analysis of existing measurements
python -m unittest discover -s tests -v
python -m scaling.validate
python -m scaling.estimate
python -m scaling.compare
python -m scaling.plot
python -m scaling.nearby
python -m scaling.book
```

The samples axes are landscape, force, time, observable. Spectra use the same first three axes and a final wavenumber axis. NPZ files contain the integer seeds, geometry, force grid, step, time samples, wavenumbers, spectral bin edges, knot distribution, maximum slope and landscape bounds. The table dimensions matter for random-number replay. Reruns use NumPy default_rng as in Series 01. Estimates use 2,000 resamples of whole landscapes for time slopes and thresholds, 500 for the main spectral collapse and 300 for intermediate-size fits. Percentile intervals are conditional on force and fitting range. Reusing the same seed across force or step changes preserves pairing. Different distributions use independent seeds. No equilibrium averaging is involved.

For the course submission, disclose assistance from ChatGPT/Codex for numerical implementation, runs, analysis, graphics and drafting.
