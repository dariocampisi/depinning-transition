# Simulation plan and validation record

## First numerical check · completed

The baseline is a 1D line with periodic neighbours, continuous heights and no thermal noise. We use a bounded, uniform distribution of force knots for the first random-field (RF) runs. Its bounded slopes simplify step selection. Random-bond (RB) runs use potential knots. Both have unit RMS force after averaging over offsets. See the [model](model.md) for units and [references](references.md) for sources.

Eight automated tests cover uniform translation, decay of a cosine mode, seed replay and revisits, energy gradients and net force, energy descent and preservation of order between lines, disorder statistics, Fourier normalization, and invalid steps or table exhaustion.

To check the time integrator in disorder, run `python -m experiments.convergence`. For each set of parameters, evolve the same eight landscapes at three steps from a flat start to dimensionless time 5. The table gives RMS differences between final height profiles, averaging over 64 sites and seeds 0 through 7. A ratio near two is consistent with the leading first-order error of Euler integration.

| Medium | Drive | Steps 0.025 and 0.0125 | Steps 0.0125 and 0.00625 | Ratio |
|---|---:|---:|---:|---:|
| RF | 0.25 | 0.0014462 | 0.000701409 | 2.06 |
| RF | 1.50 | 0.0138611 | 0.00700295 | 1.98 |
| RB | 0.25 | 0.000343431 | 0.000174447 | 1.97 |
| RB | 1.50 | 0.0232009 | 0.0119334 | 1.94 |

These drives are test points. This check supports short-time integration only. Repeat refinement for averaged observables and inferred thresholds at the times and sizes used in production.

## Design

| Component | Responsibility | Status |
|---|---|---|
| `depinning/disorder.py` | Generate a landscape once. Return force and potential at specified heights. | Reference version |
| `depinning/dynamics.py` | Instantaneous velocity, synchronous step and energy. | Reference version |
| `depinning/observables.py` | Mean velocity, squared width and one-sided FFT samples of the spectrum. | Reference version |
| `experiments/` | Choose physical protocol, seeds, sample times and convergence checks. | Step refinement implemented |
| `depinning/runner.py` | Batch independent realizations, log metadata, save individual measurements. | Planned |
| `analysis/` | Read saved measurements, bootstrap, fit and plot without running dynamics. | Planned |

Keep a clear NumPy implementation for comparison. Profile the batch runs before adding Numba. An accelerated step must reproduce forces, profiles and observables in the same medium. Use the same input arrays for comparisons so random generator differences cannot hide numerical errors.

## Next experiment · locating the transition

1. **Bracket the drive.** For RF with unit strength and uniform knots, $|f_i|\leq 3/\sqrt{2}$. The elastic force sums to zero, so $g>3/\sqrt{2}$ guarantees positive mean speed as long as the line stays in the table. Include zero drive, a high-drive control at 2.25, and intermediate values. No literature threshold is an input.
2. **Choose resolution from a pilot.** Start with 128 and 512 sites, 16 independent landscapes per size, time 64 and step 0.025. Use sparse logarithmic sample times and more frequent late-time averages. A common height range of −160 to 320 covers this pilot by the maximum principle for the elastic update. If extending time, plan for larger tables first. Retain the same landscapes across forces for paired comparisons. Reserve fresh seeds for checks.
3. **Classify cautiously.** Monitor the signed mean velocity, RMS local velocity and maximum absolute force. A small signed mean can hide activity. A static candidate needs small local residuals over a sustained interval. Compare adjacent late-time windows, double observation time and vary the residual tolerance. Report unresolved cases separately. Keep pinned samples in disorder averages. For moving states require an observable plateau that survives larger sizes and longer times.
4. **Refine the bracket.** Add drives around the change of behaviour. Compare the disorder-averaged speed with the growth of width. At criticality from a flat start, $v\sim t^{-\beta/(\nu z)}$ and $W\sim t^{\zeta/z}$ [2,5]. Work after the microscopic crossover and before the correlation length reaches the system size. Look for an interval stable to moving the fit endpoints and increasing size. A plateau in $W/(tv)$ is a consistency check while the mean speed is resolved. If used to tune the threshold, it cannot independently verify the exponent identity used to predict it.
5. **Validate.** Revisit the bracket with smaller steps, independent seeds and larger systems. Bootstrap whole realizations, carrying paired force scans and time series together. Repeat the threshold selection and fits in each replicate. Quote sensitivity to window and size alongside statistical uncertainty. If a credible interval cannot be resolved, report the bracket and the limitations.

## Getting more physics from the same runs

- **Geometry.** Define $W=\sqrt{\mathbb E[\mathrm{var}_i(h_i)]}$. Average $S(q)=|\sum_j(h_j-\bar h)e^{-iqj}|^2/N$ across samples. The stored positive frequencies are undoubled. Include conjugate weights only for a full spectral sum. Fit $S\sim q^{-(1+2\zeta)}$ away from the finite-time low-frequency plateau and lattice cutoff. Test stability to the fit range and compare $q$ with $2\sin(q/2)$. Local height differences can mask superroughness [7].
- **Dynamics.** Try collapsing $q^{1+2\zeta}S$ against $qt^{1/z}$. Use several times and system sizes. Compare a free fit with a separately labelled literature-guided collapse. An attractive plot using published exponents is not an independent measurement.
- **Transport.** For steady moving data fit $v=A(g-g_c)^\beta$ while propagating threshold uncertainty. Check how a finite-sample shift changes the result [6]. Keep the relaxation exponent $\beta/(\nu z)$ distinct from $\beta$.
- **Universality.** Compare uniform and Gaussian input knots at matched RMS force, kernel and spacing. Estimate a threshold for each before comparing exponents. A separate RF/RB comparison changes the correlator too. Vary strength and stiffness using the unit conversion in the model notes.
- **Extensions.** Quasistatic avalanches need a spring protocol holding the drive position fixed during each event [8]. Finite temperature needs a separate stochastic step and thermal seed stream [9]. Avoid mixing these events or temperature effects into the baseline force scan.

## Reproducibility and presentation

Save per-seed arrays in compressed NPZ files and one JSON manifest per run. Record commit, package versions, drive, strength, spacing, site count, table limits, knot law, interpolation, random generator and seeds, step, sample times, stopping rule and any failures. Use a distinct output directory under `runs/` for each run. Keep source, tests, parameters, compact summaries and selected figures in Git. For bulky generated data, record generation commands and checksums, and decide on storage before a long campaign.

The report has 4–5 pages. The 10–20 minute blackboard presentation has no slides. Decide the main question after numerical checks. A useful candidate sketch is the family of relaxation curves below, near and above threshold. Retain negative results and uncertainties even if only one question fits the final presentation.
