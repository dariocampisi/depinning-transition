# Depinning of an elastic line in quenched disorder
**Scientific handover for Dario Campisi · Advanced Nonlinear Physics · 28 December 2026**

[Private project](https://github.com/dariocampisi/depinning-transition) · [Model](model.md) · [Reading guide](references.md) · [Relaxation](../relaxation/README.md) · [Scaling](../scaling/README.md) · [Transport](../transport/README.md)

## 1. Start here

**Question.** If the pinning force keeps the same variance and two-point correlations, what changes when its microscopic distribution changes?

**Answer supported by the simulations.** The estimated depinning force rises by about **6.5%** when uniform force knots are replaced by Gaussian ones. Near the respective thresholds, the spectra yield similar effective roughness and dynamic exponents. The observations support a common scaling description over the measured range. They cannot establish exact universality or determine the infinite-system critical forces.

**For the next chat.** Write a 4–5 page report in English. Use plain LaTeX suitable for Overleaf and return the source as a .txt file with the figure PDFs separately. Use a single folder named **figures/** in Overleaf, regardless of the original repository directory. The oral exam is 10–20 minutes at the blackboard without slides. Explain the physics in terms the author can defend. Reserve space for references and explicit disclosure of AI assistance. This document is a record of the calculations, not a submission draft.

### Numbers to quote

All intervals below are 95% percentile bootstrap intervals for disorder sampling, conditional on the chosen analysis. Brackets give endpoints. Use fewer digits in prose.

| Quantity | Uniform knots | Gaussian knots |
|---|---:|---:|
| Finite-time threshold $F_*$ | 0.8955 [0.8938, 0.8974] | 0.9534 [0.9512, 0.9567] |
| Nearest simulated force used for spectra | 0.895 | 0.954 |
| Dynamic exponent $z$ | 1.458 [1.366, 1.488] | 1.462 [1.397, 1.532] |
| Global roughness exponent $\zeta$ | 1.244 [1.214, 1.259] | 1.240 [1.209, 1.257] |

The threshold difference, Gaussian minus uniform, is **0.05785 [0.05497, 0.06172]**. Relative to the uniform result this is **6.46% [6.13%, 6.90%]**. At the nearest sampled forces the differences in the free fits are $\Delta z=0.004$ [−0.079, 0.116] and $\Delta\zeta=-0.005$ [−0.037, 0.030]. Both intervals include zero. The different thresholds are well resolved statistically. The exponent differences are poorly resolved.

**Where to look.** In [sensitivity.csv](../data02/sensitivity.csv) use the threshold rows **u**, **g extended** and **extended Gaussian minus uniform** for 1024–16384. Read the exponent rows **u 0.895** and **g 0.954** for 512–16384. The precomputed exponent differences labelled “Gaussian minus uniform” in that file use 0.951. The initial comparison in [fits.csv](../data02/fits.csv) uses 0.948. Section 7 reproduces the comparisons above directly from the samples.

## 2. Physics and numerical model

A single-valued line $h(x,t)$ moves through a two-dimensional medium. Harmonic elasticity smooths bends, the drive favours forward motion and each location has a frozen pinning force. The model omits inertia, temperature, overhangs and long-range elasticity. The control parameter is the constant drive $F$. The order parameter is the asymptotic mean velocity in the large-system limit. At zero temperature the expected onset on the moving side is $v_{\rm ss}\propto(F-F_c)^\beta$ close enough to $F_c$ [1,2]. Here $F_c$ denotes the limiting threshold and $F_*$ its operational finite-time estimate.

With drag $\eta$, elastic constant $c$, site spacing $a$ and height-knot spacing $b$, measure time in $\eta a^2/c$, height in $b$ and force in $cb/a^2$. The dimensionless quenched Edwards–Wilkinson (qEW) equation on $L$ sites is

$$
\dot h_i=h_{i+1}+h_{i-1}-2h_i+F+f_i(h_i),\qquad h_{i+L}=h_i,\qquad h_i(0)=0.
$$

Each trial starts flat at its own fixed force. A force sweep uses fresh initial conditions on the same landscape. There is no ramp or hysteresis protocol. Periodicity applies along the line. In height, a finite nonrepeating table covers the trajectory and overflow stops the run. Local backward motion is allowed.

**Matched disorder.** The main comparison uses random-field disorder in both media. For every column draw a phase $\phi_i$ uniformly on $[0,1)$, set $m=\lfloor h_i+\phi_i\rfloor$ and $p=h_i+\phi_i-m$. Interpolate independent force knots by

$$
f_i(h_i)=(1-p)X_{i,m}+pX_{i,m+1},\quad
X_{i,m}\sim \mathcal U[-3/\sqrt{2},3/\sqrt{2}]\quad\text{or}\quad\mathcal N(0,3/2).
$$

The second Gaussian parameter is the variance. Phase averaging gives $(3/2)\int_0^1[(1-p)^2+p^2]\,dp=1$ for the variance at a fixed height. Identical interpolation, phases drawn from the same law and matching knot variance give the same ensemble covariance. Higher moments and tails differ. “Gaussian” describes the knots. The force sampled by an evolving interface need not have that distribution. The repository also implements random-bond disorder for checks. No RF versus RB comparison enters the main results.

**Integration.** Synchronous forward Euler with double precision, a NumPy reference and a compiled C kernel. A sufficient condition for an order-preserving update is $\Delta t(2+K)\le1$ with $K$ the maximum absolute force slope for that table. The code checks this per landscape. Step refinement tests accuracy separately. See [disorder.py](../depinning/disorder.py), [runner.py](../relaxation/runner.py) and [kernel.c](../relaxation/kernel.c).

## 3. What we measured

Write $\bar h=L^{-1}\sum_i h_i$ and use angle brackets for an average over frozen landscapes. The speed and global width are

$$
v_t=\frac{\langle\bar h(t)-\bar h(t/2)\rangle}{t/2},\qquad
W(t)=\left\langle L^{-1}\sum_i[h_i(t)-\bar h(t)]^2\right\rangle^{1/2}.
$$

The denominator is the window duration. The width is the square root of the ensemble mean variance. The measurements include stopped samples. A velocity normalization mistake in an early analysis was corrected before the archived fits and figures. The constant-speed regression test checks this convention.

### Locating the threshold

From a flat start, the dynamic scaling picture gives a growing length $\xi(t)\sim t^{1/z}$. In the critical regime before saturation, $W\sim t^{\zeta/z}$ and $v_t\sim t^{-\delta}$ with $\delta=\beta/(\nu z)=1-\zeta/z$ [2]. The same decay exponent survives averaging over a fixed fraction of the interval. Thus $W/(t v_t)$ should approach a constant. We adapt the diagnostic of [2, Eq. 17] to window-averaged speeds.

1. At each drive, fit the slope $s(F)$ of $\log[W/(t v_t)]$ against $\log t$ by ordinary least squares at five doubling times from 1024 through 16384.
2. Fit $s(F)=A+BF$ on the local grid and take $F_*=-A/B$. The positive and negative slopes below and above the crossing indicate slowing and sustained motion over the measured window.
3. Resample complete landscapes 2,000 times, preserving their force and time correlations. Refit both stages. Retain extrapolated bootstrap zeros.

| Medium | Forces in order | Measured slopes in order |
|---|---|---|
| Uniform | 0.892, 0.895, 0.898 | +0.107, +0.023, −0.081 |
| Gaussian | 0.948, 0.951, 0.954, 0.957 | +0.137, +0.046, −0.010, −0.088 |

For Gaussian disorder, the first three forces gave 0.95336 and 34% of bootstrap zeros lay outside the grid. Adding 0.957 on the same 24 landscapes reduced that fraction to 2.05%. The extended fit is the preferred estimate. The scan was adaptive. This diagnostic assumes the exponent identity, so it cannot independently verify it.

### Geometry and scaling

For $q=2\pi n/L>0$ the observable is

$$
S(q,t)=L^{-1}\left\langle\left|\sum_j h_j(t)e^{-iqj}\right|^2\right\rangle,\qquad
S(q,t)=q^{-(1+2\zeta)}\mathcal S\!\left(q(t/2048)^{1/z}\right).
$$

The horizontal scale tracks how far correlations have spread. The vertical power captures roughness. The reference time 2048 only sets units. The code checks Parseval's identity before averaging modes in logarithmic bins. The six times are 512, 1024, 2048, 4096, 8192 and 16384.

**Free fits.** Scan $1/z$ from 0.52 to 0.84 in steps of 0.002. At 48 log-spaced scaled wavenumbers between 0.006 and 0.16, interpolate $\log S$ against $\log q$ without extrapolation. For each trial, solve for $1+2\zeta$ by least squares to minimize the scatter over time of $\log S+(1+2\zeta)\log q$ about the mean curve. Choose the smallest RMS scatter. No time-specific offsets are fitted. Resample whole landscapes 500 times per medium. These estimates appear in Section 1.

**Fixed reference test.** Figure 10 uses the published $z=1.433$ and $\zeta=1.250$ [2] for both media. A vertical offset between media is compatible with distinct microscopic amplitudes. Keep this visual test separate from the independent fits. Exponents $\delta=0.128$, $\beta=0.245$ and $\nu=1.333$ are also literature benchmarks [2]. We have no direct asymptotic measurements of $\beta$ or $\nu$.

## 4. Force–velocity curve and finite-size check

[Figure 11](../transport/11_force_velocity.pdf) shows mean displacement divided by 2048 over $[2048,4096]$ for 1,024 sites. The 19 forces span 0.70–1.20. Both media use the same grid, time step and protocol with 16 landscapes each. Bars give pointwise 95% intervals from 5,000 bootstrap resamples. Dashed lines come from the separate 8,192-site threshold analysis. Points below those lines may still be moving. The figure is a **finite-time response**.

At $F=0.92$, between the two estimated thresholds, the two media behave differently.

| Medium | 1,024 sites, 1024–2048 | 1,024 sites, 2048–4096 | 2,048 sites, 2048–4096 |
|---|---:|---:|---:|
| Uniform | 0.290 | 0.296 | 0.290 |
| Gaussian | 0.088 | 0.029 | 0.029 |

At fixed force the uniform line sustains roughly constant speed while the Gaussian line slows. This is a useful blackboard example. It does not prove arrest at infinite time. The size check repeats six forces (0.86, 0.895, 0.92, 0.955, 0.98, 1.05) on independent 2,048-site ensembles. The largest change in magnitude is a late speed difference of −0.019 [−0.041, 0.003] for uniform disorder at 0.895. A size effect there remains plausible. See [velocity.csv](../transport/velocity.csv).

## 5. Simulation record and limitations

| Series | Sites | Last time | Landscapes per medium | Purpose |
|---|---:|---:|---:|---|
| 01, uniform only | 128–4096 | 128–8192 | 16–64 per run | Exploratory scans, arrest, step checks, geometry |
| 02, Gaussian scout | 1024 | 1024 | 20 | Bracket the transition |
| 02, matched scans | 2048 | 4096 | 36 | Thresholds 0.89269 and 0.94933 |
| 02, half step | 2048 | 4096 | 12 reused | Test time discretization |
| 02, intermediate | 4096 | 8192 | 24 | Thresholds 0.89275 and 0.95015 |
| 02, long | 8192 | 16384 | 24 reused across forces | Main thresholds and spectra |
| Transport | 1024 and 2048 | 4096 | 16 per size | Matched response and size check |

Series 01 contains 2,448 trajectories plus three illustrative profiles on one sample. Series 02 contains 1,228 trajectories including repeats. Transport adds 800. The total is 4,476 measurement trajectories plus three illustrative ones. A trajectory is a run at one force and step. Many trajectories share a landscape. The 8,192-site comparison uses 24 independent landscapes per medium, not thousands.

- **Earlier evidence.** The longest uniform scan in Series 01 gave 0.8950 [0.8933, 0.8970] for 4,096 sites and 48 landscapes. At $F=0.88$ and $t=1024$, 26/64 lines of length 128 and 0/32 of length 1,024 had maximum absolute site velocity below $10^{-7}$. This operational arrest criterion is size sensitive. See [estimates.csv](../results/estimates.csv) and [transport.csv](../results/transport.csv).
- **Step and time.** Series 01 mainly used 0.10 with checks at 0.05 and 0.025. Series 02 and transport use 1/16. On the paired subset of Series 02, halving to 1/32 shifted $F_*$ by about −0.000050 for uniform and −0.0000002 for Gaussian disorder. Starting the long fit at 512 gives 0.89511 and 0.95298. Starting at 2048 gives 0.89574 and 0.95273.
- **Force sensitivity.** Over 512–16384 the effective speed decay exponent falls from 0.205 to 0.100 as uniform drive increases from 0.892 to 0.898. For Gaussian knots it falls from 0.234 to 0.129 between 0.948 and 0.954. A centred finite difference of log speed over 0.006 grows approximately as $t^{0.50}$ and $t^{0.55}$ respectively. These are exploratory response estimates.
- **Alternative spectral checks.** A fixed-band slope over $0.05\le q\le0.5$ at 16384 gives effective roughness 1.213 at 0.895 and 1.224 at 0.948. The initial four-time fits reduce the RMS log error on the two later spectra from 1.243 to 0.145 and 1.346 to 0.158 on the same trajectories [prediction table](../data02/prediction.csv). A convincing collapse can occur off the estimated threshold.
- **Limits.** Windows, size, grid choice, adaptive force selection and model assumptions contribute systematic uncertainties outside the bootstrap intervals. Length, force grids and end times changed together across Series 02. We did not perform a full finite-size scaling extrapolation. Restrict conclusions to effective exponents and finite-time estimates. Avalanches, thermal creep, a steady-state fit of $\beta$ and a precise thermodynamic limit are outside the completed work.

## 6. Proposed report and figure choices

A possible title is **Depinning of an elastic line: disorder-dependent thresholds and dynamic scaling**. Lead with the physical question. Give the reader an intuitive picture of pinning, then show how the measurements distinguish a shifted threshold from altered critical behaviour.

| Approximate space | Purpose | Evidence |
|---|---|---|
| 0.5 page | Motivate drive versus pinning and define the order parameter | A sketch or 01 |
| 0.75 page | Introduce qEW, matching of disorder and numerical method | Equation, dimensions, sampling |
| 1 page | Show the response and explain slow transients | 11 and the example at 0.92 |
| 1.5 pages | Explain the drift criterion and test dynamic scaling | 10 and a small free-fit table |
| 0.75 page | Limitations, conclusion, disclosure and references | Size check and uncertainties |

**Use 11 and 10 first.** Add 01 if space permits. The numbers below are archive IDs. Renumber in order of appearance in the report. Vector PDFs are available alongside PNG and SVG copies in the repository. In the companion archive all eleven PDF plots are together in **figures/**.

| PDF filename | Content and caution |
|---|---|
| 01_motion.pdf | One 128-site landscape at 0.55, 0.88 and 1.05. Illustrative only. |
| 02_transport.pdf | Uniform disorder, observation time and operational arrest. |
| 03_threshold.pdf | Earlier uniform drift method at 4,096 sites. |
| 04_roughness.pdf | Fixed-band roughness at 4,096 sites. |
| 05_disorder.pdf | Earlier matched thresholds at 2,048 sites. |
| 06_collapse.pdf | Raw and rescaled spectra at 0.895 and **0.948**. Gaussian fit here is $z=1.397$, $\zeta=1.259$. |
| 07_relaxation.pdf | Fixed-band slopes and speeds at the same two initial drives. |
| 08_response.pdf | Three drives per law, prior to adding 0.957. |
| 09_nearby.pdf | Decay and roughness versus distance from the fitted threshold. |
| 10_summary.pdf | Preferred thresholds and **fixed published exponents** at 0.895 and **0.954**. |
| 11_force_velocity.pdf | Matched finite-time velocity curves and independent threshold markers. |

**Caption for 11.** Mean centre-of-mass velocity over $2048\le t\le4096$ versus drive for 1,024 sites and 16 landscapes per medium. Bars give 95% bootstrap intervals. Lines connect sampled forces. Vertical dashes mark the thresholds estimated independently from the longer 8,192-site runs. Finite observation time rounds the onset.

**Caption for 10.** Left, zeros of the fitted time drift of $W/(t v_t)$ with 95% bootstrap bands for the crossing forces. Right, spectra at six times from 512 to 16384 rescaled with $z=1.433$ and $\zeta=1.250$ [2]. The drives are 0.895 and 0.954. Both panels use 8,192 sites and 24 landscapes per medium. The residual amplitude difference is visible.

**Oral route for 12 minutes.** Draw a rough line and its competing forces (2 min). Write the equation and sketch the two velocity curves, marking 0.92 (3 min). Explain why slow transients require a second criterion and derive the width-to-displacement ratio (3 min). Draw the moving crossover in $S(q,t)$, explain rescaling and finish with the threshold shift and uncertainty (4 min).

**Suggested disclosure, to adapt to the final workflow.** “I used ChatGPT and Codex to assist with literature searches, implementing and running the simulations, analysing the data, producing the figures and drafting the report.” Do not claim independent checks by the author unless performed.

## 7. Verification and references

For the script below use the full repository. The companion archive is for writing and contains the figure PDFs and numerical tables. From the repository root, install requirements.txt, run **python -m unittest discover -s tests** and **python -m scaling.validate**. All 15 tests passed and the audit accepted 1,228 scaling trajectories. The code below recomputes the main estimates without regenerating landscapes. Row zero of every resampling array is the original point estimate. The two law-specific bootstrap streams are independent.

~~~python
from scaling.compare import joined
from scaling.estimate import ci, crossing, select, collapse

roots, fits = [], []
for tag, drive in [('u', 0.895), ('g', 0.954)]:
    data = joined(tag, extended=True)
    force, slope, root = crossing(data, 0., 2., 1024, 16384)
    fit = collapse(select(data, drive))
    print(tag, ci(root), ci(fit['z']), ci(fit['zeta']))
    roots.append(root)
    fits.append(fit)
print('threshold difference', ci(roots[1] - roots[0]))
print('percent shift', ci(100 * (roots[1] / roots[0] - 1)))
for key in ['z', 'zeta']:
    print(key, ci(fits[1][key] - fits[0][key]))
~~~

The main commands for reanalysis are **python -m scaling.estimate**, **python -m scaling.compare** and **python -m transport.curve**. They rewrite derived tables or plots. Raw NPZ files store the seeds and run settings. Use the same table bounds and array shapes for replay. Full parameters and regeneration commands appear in the three linked experiment notes. The older Series 02 ZIP predates the matched transport experiment.

### Sources for the report

1. E. E. Ferrero, S. Bustingorry, A. B. Kolton and A. Rosso, [Numerical approaches on driven elastic interfaces in random media](https://arxiv.org/abs/1304.0119), *Comptes Rendus Physique* **14** (2013), [DOI](https://doi.org/10.1016/j.crhy.2013.08.002). Introduction, model and force–velocity picture.
2. E. E. Ferrero, S. Bustingorry and A. B. Kolton, [Nonsteady relaxation and critical exponents at the depinning transition](https://arxiv.org/abs/1211.7275), *Phys. Rev. E* **87**, 032122 (2013), [DOI](https://doi.org/10.1103/PhysRevE.87.032122), [erratum](https://doi.org/10.1103/PhysRevE.87.069901). Use Eq. 17 for the relaxation criterion and Eqs. 21–24 for benchmarks. Our interpolation and windowed velocity convention are project choices. Threshold values depend on the microscopic model.
3. A. B. Kolton, A. Rosso, E. V. Albano and T. Giamarchi, [Short-time relaxation of a driven elastic string in a random medium](https://arxiv.org/abs/cond-mat/0608386) (2006). Background on flat-start relaxation.
4. A. B. Kolton, S. Bustingorry, E. E. Ferrero and A. Rosso, [Uniqueness of the thermodynamic limit for driven disordered elastic interfaces](https://arxiv.org/abs/1308.4329) (2013). Geometry and finite-size bias for vertically periodic samples. The present simulations use nonrepeating heights.

For a short report start with [1] and [2]. Cite the repository or describe the simulations for all project-specific values. The literature supplies context and benchmarks.
