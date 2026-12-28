# Series 01 · From motion to finite-time arrest

[Four captioned figures](../figures/depinning-figures.pdf) · [Animation](../figures/motion.mp4) · [Data](../results/) · [Model](../docs/model.md) · [Sources](../docs/references.md)

## Main result

The working threshold is **about 0.895** for the dimensionless, unit-strength random-field model with uniform force knots and linear interpolation. The longest series gives 0.8950 (95% paired bootstrap interval 0.8933–0.8970). This is a finite-time estimate for choosing follow-up forces. No thermodynamic extrapolation has been performed.

![Force response and arrest probability](../figures/02_transport.png)

At drive 0.80 and length 1024, the mean speed over [64,128] is 0.111, falling to 0.00230 over [512,1024]. At drive 1.00 the corresponding means are 0.463 and 0.463. Near the transition the distinction between slow motion and arrest depends on the observation window. At drive 0.88, 26 of 64 lines of length 128 satisfy the maximum absolute velocity test at time 1024. The count becomes 27 for tolerance 1e-6 and 26 for 1e-8. At length 1024, none of 32 satisfies any of these tolerances. The stricter last-quarter criterion is recorded separately.

## Estimator and uncertainties

Use the mean speed $v_t$ from the centre-of-mass displacement over $[t/2,t]$, averaged across landscapes, and $W(t)$ from the square root of the mean spatial variance. This replaces instantaneous velocity in the ratio of Ferrero et al. [2] with a window average. A power law and its fixed-fraction time average have the same exponent. The window reduces noise. Compute the drift

$$
s(F)=\mathrm{slope}\left(\log[W(t)/(t v_t)]\ \mathrm{vs.}\ \log t\right).
$$

Fit the slope by ordinary least squares at four doubling times. Fit a straight line to the resulting drift versus force across the local grid and take its zero. This uses the critical scaling relation. The sum of the two measured temporal powers is therefore not an independent test of that relation. The two shorter high-resolution campaigns use a different force grid from the longest run. Time, grid, size and sample fluctuations may all affect the shift.

| Run | Sites | Samples | Step | Window ends | Estimate | 95% interval |
|---|---:|---:|---:|---|---:|---|
| zoom | 2048 | 48 | 0.10 | 512–4096 | 0.8933 | 0.8898–0.8969 |
| fine | 2048 | 24 | 0.05 | 512–4096 | 0.8929 | 0.8871–0.8987 |
| geometry | 4096 | 48 | 0.10 | 512–4096 | 0.8934 | 0.8917–0.8952 |
| long | 4096 | 48 | 0.10 | 1024–8192 | 0.8950 | 0.8933–0.8970 |
| long, later fit | 4096 | 48 | 0.10 | 2048–8192 | 0.8958 | 0.8938–0.8983 |

Percentile intervals use 2,000 resamples of whole realizations, preserving correlations across forces and times. The linear estimator allows extrapolation. The final CSV column tracks the fraction of resamples with roots outside the local grid. No bootstrap roots were dropped. Arrest fractions use 95% Wilson intervals. Time-window and model biases are separate from these intervals.

At fixed drive 0.895 in the longest scan, the effective decay and growth powers are 0.150 and 0.852. Neither gives the steady-state velocity exponent by itself. In the independent geometry ensemble the log–log slope of the mean spectrum over 0.05 to 0.5 gives an effective roughness exponent of 1.193 at time 4096 (95% interval 1.173–1.211). Changing the band gives 1.183 to 1.207. The fitted value is below the asymptotic reference of 1.25 [2]. The profiles are still evolving. Do not claim asymptotic agreement or a new universality class from these fits.

## Checks and reproducibility

The C routine uses double precision without fast math. It implements the same synchronous Euler step as the NumPy reference. Eleven tests include direct comparisons for both disorder types and knot laws. The compiled routine is temporary. Its conservative step limit is checked on every trajectory. At fixed seeds and length 2048, the paired threshold shift on halving the step is about 0.000004 (95% interval −0.000086 to 0.000085). Individual velocities are more sensitive. For example, at 0.895 the same change raises mean late speed by 0.00138. The time step of 0.10 is suitable for this exploratory threshold scan. Refine it before high-precision transport fits.

From the repository root, use Python 3.12 with NumPy 2.3.5, Matplotlib 3.10.8 and PyMuPDF 1.26.6. A C compiler (cc or set CC) on Linux or macOS is required for new trajectories and tests. FFmpeg with libx264 is used for the silent movie. Limit memory and threads by setting WORKERS to 1 or 2 on smaller machines. The default is 6.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
# Optional regeneration of measurements. Existing outputs will be replaced.
python -m relaxation.scan pilot small wide half check zoom fine long
python -m relaxation.geometry
python -m relaxation.profiles
# Reanalysis and plots using the archived measurements
python -m relaxation.analysis
python -m relaxation.validation
python -m relaxation.plots
python -m relaxation.visual
python -m relaxation.atlas
```

The force scan, spectral and time-step runs cover 2,448 trajectories. The illustrative animation adds three runs on the same landscape. The NPZ files include seeds and times. The sample array axes are realization, force, time, observable. Spectra use bins of positive Fourier modes, storing mean intensity and arithmetic mean wavenumber. Profiles use force, time and site axes. The three CSV tables contain late speeds and arrest counts, slopes and threshold estimates, and paired step differences. The random generator is NumPy default_rng with integer seeds. Tables use fixed bounds within each paired experiment. The C routine checks for overflow. No histories were dropped. See scan.py for the full run grid. Only selected height snapshots and binned spectra are retained alongside the sampled time series.

Next, hold the grid and time range fixed across sizes, extend the relaxation measurements, and check spectral scaling before attempting a steady velocity fit. For the ANP report, disclose the use of ChatGPT/Codex for code, simulations, analysis and drafting.
