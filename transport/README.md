# Force–velocity characteristic

![Finite-time response in two media](11_force_velocity.png)

**Suggested caption.** Mean centre-of-mass velocity versus driving force for a flat elastic line of 1,024 sites. We average displacement over times 2,048 to 4,096 and over 16 independent landscapes per medium. Bars give pointwise 95% bootstrap intervals, often smaller than the markers. Lines connect measured points. Vertical dashed lines show independent finite-time threshold estimates from the [long runs](../scaling/README.md) at 8,192 sites. The rounding near these lines includes transient motion.

## Reading the curve

At a drive of 0.92 the uniform line has nearly constant mean velocity, while the Gaussian line slows substantially. The velocities in the consecutive windows [1,024, 2,048] and [2,048, 4,096] are 0.290 and 0.296 for uniform disorder, and 0.088 and 0.029 for Gaussian disorder. This illustrates the threshold shift. A stationary velocity exponent cannot be extracted reliably from these windows alone.

## Reproduction

Run from the root using the existing requirements. To replot run `python -m transport.curve`. To regenerate the four NPZ files first run `WORKERS=4 python -m transport.scan` with a C compiler. Each file records centre-of-mass heights by landscape, force and time, together with the parameters and seeds. Each force starts from a flat line on the same landscape within a group. Different groups use independent seeds. No stopped trajectories are removed.

Both media use the [same model](../docs/model.md) with unit RMS random-field disorder and a time step of 1/16. The 19 forces at 1,024 sites and six checks at 2,048 sites give 800 trajectories in total. The CSV contains window velocities, the paired change between [1,024, 2,048] and [2,048, 4,096], and the difference between sizes at the same late times. For each group we draw 5,000 bootstrap samples of complete landscapes. These intervals describe sampling fluctuations at fixed measurement settings. They do not cover systematic errors from the finite time and length.

## Size check

Doubling the line length at the same six forces preserves the contrast between the two media. At 0.92 the late velocity changes from 0.296 to 0.290 for uniform disorder and from 0.0292 to 0.0286 for Gaussian disorder. The largest absolute change in our check occurs at 0.895 for uniform disorder, where the difference is −0.019 (95% interval −0.041 to 0.003). This test has limited resolution near onset. It provides no infinite-size extrapolation.
